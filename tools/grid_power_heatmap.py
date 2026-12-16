#!/usr/bin/env python3
"""Paint the surface power density onto the real grid surfaces, one file per grid.

WHY THIS EXISTS

``DiagnosticsManager::writePowerDensityMap`` writes ``<tag>_ALL_power_density.vtk`` as a
POLYDATA holding ONLY the boundary triangles that received at least one deposit -- about
0.6 % of the metal in a typical run (20.9 cm^2 of ~3600 cm^2 for Multi_beamlet-2). That keeps
the file proportional to the wetted area, but it means ParaView shows scattered specks with
no recognisable grid behind them, and there is no way to step through the electrodes one at
a time.

This tool reconstructs the missing surface from data the run already wrote, so nothing has
to be re-simulated:

  * ``<tag>_geometry_solids.vtk`` -- a STRUCTURED_POINTS field of ``material_id`` per mesh
    node, 0 for vacuum and the solid's boundary id (>= 7) inside an electrode.
  * ``<tag>_ALL_power_density.vtk`` -- the wetted triangles with their power.
  * the case JSON -- solid names and z extents, so each electrode gets its own named file.

It extracts the exposed voxel faces of each electrode, re-bins the triangle power onto them,
and writes one POLYDATA per electrode. Power is conserved exactly: every triangle's watts are
moved whole onto its nearest face, and the density is then watts divided by the face area, so
the per-grid totals still reconcile with ``<tag>_ALL_power_density_summary.txt``.

WHY VOXEL FACES RATHER THAN THE MARCHING-CUBES SURFACE

The library's triangulation is reachable only from inside the C++ run. The ``material_id``
field is a node-centred sampling of the same solids, and the faces between a solid node and a
vacuum node are an exact, if blocky, rendering of the boundary at the mesh scale. At 0.5 mm on
a 160 mm plate the blockiness is invisible, and the faces have the considerable advantage of
being a regular lattice, which makes the nearest-face lookup exact instead of approximate.

READ THE IMPACT COUNT BEFORE THE DENSITY

Each face is 0.25 mm^2. With a few hundred macroparticles reaching a grid, a face that shows
50 kW/cm^2 was hit by one macroparticle, not by a resolved heat flux. The ``impacts`` array is
carried through for exactly this reason -- threshold on it before believing a hot spot.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import struct
import sys
from typing import Any

import numpy as np

# Channel arrays carried through from the C++ writer, in the order it writes them.
CHANNELS = [
    "Pd_Total_MW_per_m2",
    "Pd_Hminus_MW_per_m2",
    "Pd_H0_MW_per_m2",
    "Pd_Hplus_MW_per_m2",
    "Pd_H2plus_MW_per_m2",
    "Pd_H2neutral_MW_per_m2",
    "Pd_H3plus_MW_per_m2",
    "Pd_Electrons_MW_per_m2",
    "Pd_ElectronsSurface_MW_per_m2",
    "Pd_ElectronsVolume_MW_per_m2",
    "Pd_Unclassified_MW_per_m2",
]

# The six face directions of a voxel, as (axis, sign).
FACE_DIRS = [(0, -1), (0, +1), (1, -1), (1, +1), (2, -1), (2, +1)]


# --------------------------------------------------------------------------------------
# Readers
# --------------------------------------------------------------------------------------

def read_structured_points_header(path: str) -> dict[str, Any]:
    """Parse the ASCII header of a binary STRUCTURED_POINTS file.

    Only the header is read; the payload is left on disk for np.memmap, because the geometry
    export is ~0.5 GB and holding it resident would make this tool unusable on a login node.
    """
    with open(path, "rb") as handle:
        head = handle.read(4096)

    def field(name: str, count: int, cast):
        match = re.search((r"^%s\s+(.*)$" % name).encode(), head, re.M)
        if match is None:
            raise ValueError("%s: no %s line in header" % (path, name))
        parts = match.group(1).split()
        if len(parts) < count:
            raise ValueError("%s: malformed %s line" % (path, name))
        return [cast(p) for p in parts[:count]]

    dims = field("DIMENSIONS", 3, int)
    origin = field("ORIGIN", 3, float)
    spacing = field("SPACING", 3, float)

    marker = b"LOOKUP_TABLE default\n"
    pos = head.find(marker)
    if pos < 0:
        raise ValueError("%s: no LOOKUP_TABLE marker" % path)

    return {
        "dims": dims,
        "origin": origin,
        "spacing": spacing,
        "offset": pos + len(marker),
    }


def read_power_polydata(path: str) -> dict[str, Any]:
    """Read the wetted-triangle POLYDATA written by writePowerDensityMap.

    Hand-rolled rather than via the VTK module so the tool runs anywhere numpy does; the
    writer is hand-rolled big-endian for the same reason.
    """
    data = open(path, "rb").read()

    pos = data.index(b"POINTS")
    end = data.index(b"\n", pos)
    npoints = int(data[pos:end].split()[1])
    off = end + 1
    points = np.frombuffer(data, dtype=">f4", count=npoints * 3, offset=off).reshape(-1, 3)
    off += npoints * 12

    pos = data.index(b"POLYGONS", off)
    end = data.index(b"\n", pos)
    ntri = int(data[pos:end].split()[1])
    off = end + 1
    polys = np.frombuffer(data, dtype=">i4", count=ntri * 4, offset=off).reshape(-1, 4)
    if not np.all(polys[:, 0] == 3):
        raise ValueError("%s: expected triangles only" % path)
    tris = polys[:, 1:]

    arrays: dict[str, np.ndarray] = {}
    # The C++ writer emits "SCALARS <name> <type> 1", with the optional component count
    # present; accept it with or without, so the reader survives either spelling.
    for match in re.finditer(rb"SCALARS (\S+) (\S+?)(?: \d+)?\nLOOKUP_TABLE default\n", data):
        name = match.group(1).decode()
        kind = match.group(2).decode()
        dtype = ">f4" if kind == "float" else ">i4"
        arrays[name] = np.frombuffer(data, dtype=dtype, count=ntri, offset=match.end())

    return {"points": points, "tris": tris, "arrays": arrays, "ntri": ntri}


def electrode_groups(case_json: str) -> list[dict[str, Any]]:
    """One entry per electrode worth its own file, from the authored solids.

    Solids are grouped by boundary id, because that is the only identity the power data
    carries (``row_id`` is the impacting particle's boundary). Within a boundary id, a solid
    whose z extent is strictly contained in another's is a sub-feature of it -- the chamfer
    mask on the plasma grid, for instance -- and is folded in rather than written separately.
    Two solids that merely share an id without nesting, as the extraction and suppressor
    grids do, each keep their own file and are separated by z.
    """
    doc = json.load(open(case_json))
    solids = doc.get("geometry", {}).get("solids", [])
    if not solids:
        raise ValueError("%s: no geometry.solids" % case_json)

    by_id: dict[int, list[dict[str, Any]]] = {}
    for solid in solids:
        bid = int(solid.get("boundaryId", 0))
        if bid < 7:
            continue
        zs = solid.get("zProfileMeters") or []
        if not zs:
            continue
        by_id.setdefault(bid, []).append(
            {"name": str(solid.get("name") or "solid%d" % bid),
             "zmin": float(min(zs)), "zmax": float(max(zs))}
        )

    groups: list[dict[str, Any]] = []
    for bid in sorted(by_id):
        members = by_id[bid]
        kept = []
        for s in members:
            nested = any(
                o is not s
                and o["zmin"] <= s["zmin"]
                and s["zmax"] <= o["zmax"]
                and (o["zmax"] - o["zmin"]) > (s["zmax"] - s["zmin"])
                for o in members
            )
            if not nested:
                kept.append(s)
        span_min = min(s["zmin"] for s in members)
        span_max = max(s["zmax"] for s in members)
        for s in sorted(kept, key=lambda e: e["zmin"]):
            groups.append({
                "name": s["name"],
                "boundary_id": bid,
                "zmin": s["zmin"],
                "zmax": s["zmax"],
                "slab_zmin": span_min,
                "slab_zmax": span_max,
            })
    return groups


# --------------------------------------------------------------------------------------
# Surface extraction
# --------------------------------------------------------------------------------------

def exposed_faces(material: np.memmap,
                  boundary_id: int,
                  k0: int,
                  k1: int) -> tuple[np.ndarray, np.ndarray]:
    """Voxel faces of ``boundary_id`` that touch non-solid, over mesh planes [k0, k1).

    Returns ``(nodes, dirs)``: the integer node index (i, j, k) owning each face, and the
    index into FACE_DIRS of the direction it faces. One plane of padding is read on each
    side so a face on the slab's own end plane is still tested against a real neighbour
    rather than against the edge of the array.
    """
    nz, ny, nx = material.shape
    p0 = max(0, k0 - 1)
    p1 = min(nz, k1 + 1)
    slab = np.asarray(material[p0:p1]) == boundary_id  # (k, j, i)

    nodes_all = []
    dirs_all = []
    for d, (axis, sign) in enumerate(FACE_DIRS):
        # Array axis order is (k, j, i) = (z, y, x), so a shift along world axis `axis`
        # is a shift along array axis 2 - axis.
        arr_axis = 2 - axis
        neighbour = np.roll(slab, -sign, axis=arr_axis)

        # np.roll wraps; the wrapped plane is not a real neighbour, so treat it as vacuum.
        wrap = [slice(None)] * 3
        wrap[arr_axis] = -1 if sign > 0 else 0
        neighbour = neighbour.copy()
        neighbour[tuple(wrap)] = False

        exposed = slab & ~neighbour
        kk, jj, ii = np.nonzero(exposed)
        if kk.size == 0:
            continue
        kk = kk + p0
        keep = (kk >= k0) & (kk < k1)
        if not np.any(keep):
            continue
        nodes_all.append(np.stack([ii[keep], jj[keep], kk[keep]], axis=1).astype(np.int32))
        dirs_all.append(np.full(int(keep.sum()), d, dtype=np.int8))

    if not nodes_all:
        return np.zeros((0, 3), np.int32), np.zeros(0, np.int8)
    return np.concatenate(nodes_all), np.concatenate(dirs_all)


def face_centers(nodes: np.ndarray,
                 dirs: np.ndarray,
                 origin: list[float],
                 spacing: list[float]) -> np.ndarray:
    """World coordinates of each face centre: the node, offset half a cell along its normal."""
    h = np.asarray(spacing, dtype=np.float64)
    o = np.asarray(origin, dtype=np.float64)
    centers = o + nodes.astype(np.float64) * h
    for d, (axis, sign) in enumerate(FACE_DIRS):
        sel = dirs == d
        if np.any(sel):
            centers[sel, axis] += 0.5 * sign * h[axis]
    return centers


def face_half_keys(nodes: np.ndarray, dirs: np.ndarray) -> np.ndarray:
    """Integer key per face on the half-cell lattice.

    A face centre always lands on half-integer multiples of the cell size, so doubling the
    node index and adding the direction sign gives an exact integer address. That makes the
    nearest-face search a dictionary lookup over a small neighbourhood instead of a distance
    computation against every face.
    """
    keys = nodes.astype(np.int64) * 2
    for d, (axis, sign) in enumerate(FACE_DIRS):
        sel = dirs == d
        if np.any(sel):
            keys[sel, axis] += sign
    return keys


# --------------------------------------------------------------------------------------
# Re-binning
# --------------------------------------------------------------------------------------

def assign_triangles(power: dict[str, Any],
                     boundary_id: int,
                     keys: np.ndarray,
                     centers: np.ndarray,
                     origin: list[float],
                     spacing: list[float],
                     search: int) -> tuple[np.ndarray, dict[str, np.ndarray], int, float]:
    """Move each wetted triangle's power onto the nearest exposed face of the same electrode.

    Returns ``(per_face_scalars, per_face_channels, unassigned_count, unassigned_W)``. A
    triangle that finds no face within ``search`` half-cells is reported rather than dropped
    silently, because a large unassigned fraction means the two surfaces have drifted apart
    and the resulting map would be quietly wrong.
    """
    arrays = power["arrays"]
    row = arrays["row_id"]
    sel = np.nonzero(row == boundary_id)[0]

    nfaces = keys.shape[0]
    net = np.zeros(nfaces, np.float64)
    gross = np.zeros(nfaces, np.float64)
    impacts = np.zeros(nfaces, np.int32)
    chan_w = {name: np.zeros(nfaces, np.float64) for name in CHANNELS}

    if sel.size == 0 or nfaces == 0:
        return (
            {"net_power_W": net, "gross_power_W": gross, "impacts": impacts},
            chan_w, 0, 0.0,
        )

    lookup: dict[tuple[int, int, int], int] = {}
    for idx in range(nfaces):
        lookup[(int(keys[idx, 0]), int(keys[idx, 1]), int(keys[idx, 2]))] = idx

    pts = power["points"].astype(np.float64)
    tris = power["tris"]
    centroids = pts[tris[sel]].mean(axis=1)

    area_cm2 = arrays["area_cm2"][sel].astype(np.float64)
    tri_net = arrays["net_power_W"][sel].astype(np.float64)
    tri_gross = arrays["gross_power_W"][sel].astype(np.float64)
    tri_impacts = arrays["impacts"][sel].astype(np.int64)
    # Undo the writer's density normalisation to recover watts per channel:
    #   Pd[MW/m^2] = 1e-2 * W / area_cm2   =>   W = 1e2 * Pd * area_cm2
    tri_chan = {
        name: 1.0e2 * arrays[name][sel].astype(np.float64) * area_cm2
        for name in CHANNELS if name in arrays
    }

    h = np.asarray(spacing, dtype=np.float64)
    o = np.asarray(origin, dtype=np.float64)
    # Centroid position on the half-cell lattice, rounded to the nearest integer address.
    half = np.rint(2.0 * (centroids - o) / h).astype(np.int64)

    offsets = [
        (dx, dy, dz)
        for dx in range(-search, search + 1)
        for dy in range(-search, search + 1)
        for dz in range(-search, search + 1)
    ]
    offsets.sort(key=lambda t: t[0] * t[0] + t[1] * t[1] + t[2] * t[2])

    unassigned = 0
    unassigned_w = 0.0

    for n in range(sel.size):
        base = half[n]
        best = -1
        best_d2 = None
        for dx, dy, dz in offsets:
            key = (int(base[0]) + dx, int(base[1]) + dy, int(base[2]) + dz)
            idx = lookup.get(key)
            if idx is None:
                continue
            delta = centers[idx] - centroids[n]
            d2 = float(delta @ delta)
            if best_d2 is None or d2 < best_d2:
                best_d2 = d2
                best = idx
        if best < 0:
            unassigned += 1
            unassigned_w += float(tri_net[n])
            continue
        net[best] += tri_net[n]
        gross[best] += tri_gross[n]
        impacts[best] += int(tri_impacts[n])
        for name, values in tri_chan.items():
            chan_w[name][best] += values[n]

    return (
        {"net_power_W": net, "gross_power_W": gross, "impacts": impacts},
        chan_w, unassigned, unassigned_w,
    )


# --------------------------------------------------------------------------------------
# Writer
# --------------------------------------------------------------------------------------

def write_quad_polydata(path: str,
                        nodes: np.ndarray,
                        dirs: np.ndarray,
                        origin: list[float],
                        spacing: list[float],
                        cell_arrays: list[tuple[str, np.ndarray, str]],
                        title: str) -> None:
    """Write the faces as a binary POLYDATA of quads, sharing coincident corners.

    Corners are deduplicated on the integer lattice, which roughly quarters the point count
    and, more usefully, makes the surface watertight so ParaView's normals and any downstream
    filter behave.
    """
    h = np.asarray(spacing, dtype=np.float64)
    o = np.asarray(origin, dtype=np.float64)

    # The four corners of a face, as integer offsets on the half-cell lattice.
    corner_offsets = {}
    for d, (axis, sign) in enumerate(FACE_DIRS):
        perp = [a for a in (0, 1, 2) if a != axis]
        quad = []
        for sa, sb in ((-1, -1), (+1, -1), (+1, +1), (-1, +1)):
            off = [0, 0, 0]
            off[axis] = sign
            off[perp[0]] = sa
            off[perp[1]] = sb
            quad.append(tuple(off))
        corner_offsets[d] = quad

    base = nodes.astype(np.int64) * 2
    nfaces = nodes.shape[0]

    point_index: dict[tuple[int, int, int], int] = {}
    point_keys: list[tuple[int, int, int]] = []
    quads = np.empty((nfaces, 4), dtype=np.int64)

    for d in range(len(FACE_DIRS)):
        sel = np.nonzero(dirs == d)[0]
        if sel.size == 0:
            continue
        for c, off in enumerate(corner_offsets[d]):
            keys = base[sel] + np.asarray(off, dtype=np.int64)
            for row, face in enumerate(sel):
                key = (int(keys[row, 0]), int(keys[row, 1]), int(keys[row, 2]))
                idx = point_index.get(key)
                if idx is None:
                    idx = len(point_keys)
                    point_index[key] = idx
                    point_keys.append(key)
                quads[face, c] = idx

    pts = (o + np.asarray(point_keys, dtype=np.float64) * 0.5 * h).astype(">f4")

    with open(path, "wb") as out:
        out.write(b"# vtk DataFile Version 3.0\n")
        out.write((title + "\n").encode())
        out.write(b"BINARY\nDATASET POLYDATA\n")
        out.write(b"POINTS %d float\n" % pts.shape[0])
        out.write(pts.tobytes())

        out.write(b"\nPOLYGONS %d %d\n" % (nfaces, 5 * nfaces))
        conn = np.empty((nfaces, 5), dtype=">i4")
        conn[:, 0] = 4
        conn[:, 1:] = quads
        out.write(conn.tobytes())

        out.write(b"\nCELL_DATA %d\n" % nfaces)
        for name, values, kind in cell_arrays:
            # Same spelling as writeVTKFloatScalars/writeVTKIntScalars in the C++ writer,
            # so both families of file read back through the same parser.
            if kind == "float":
                out.write(b"\nSCALARS %s float 1\nLOOKUP_TABLE default\n" % name.encode())
                out.write(values.astype(">f4").tobytes())
            else:
                out.write(b"\nSCALARS %s int 1\nLOOKUP_TABLE default\n" % name.encode())
                out.write(values.astype(">i4").tobytes())
        out.write(b"\n")


# --------------------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Paint surface power density onto the real grid surfaces, one file per "
                    "electrode, from data an existing run already wrote.")
    parser.add_argument("case_dir",
                        help="run output directory (the one holding VTK/, Summary/, Data/)")
    parser.add_argument("--tag", default=None,
                        help="file tag; inferred from the directory name if omitted")
    parser.add_argument("--species", default="ALL",
                        help="which <tag>_<species>_power_density.vtk to read (default ALL)")
    parser.add_argument("--out", default=None,
                        help="output directory (default <case_dir>/VTK/PowerMaps)")
    parser.add_argument("--search", type=int, default=3,
                        help="nearest-face search radius in half-cells (default 3)")
    parser.add_argument("--crop-mm", type=float, default=None,
                        help="keep only faces within this transverse half-width of the axis, "
                             "to cut the plate down to the beam region")
    args = parser.parse_args(argv)

    case_dir = os.path.abspath(args.case_dir)
    tag = args.tag or os.path.basename(case_dir)

    vtk_dir = os.path.join(case_dir, "VTK")
    geom_vtk = os.path.join(vtk_dir, "%s_geometry_solids.vtk" % tag)
    power_vtk = os.path.join(vtk_dir, "%s_%s_power_density.vtk" % (tag, args.species))
    case_json = os.path.join(case_dir, "%s.json" % tag)

    for path in (geom_vtk, power_vtk, case_json):
        if not os.path.isfile(path):
            parser.error("missing required input: %s" % path)

    out_dir = args.out or os.path.join(vtk_dir, "PowerMaps")
    os.makedirs(out_dir, exist_ok=True)

    header = read_structured_points_header(geom_vtk)
    nx, ny, nz = header["dims"]
    origin = header["origin"]
    spacing = header["spacing"]
    material = np.memmap(geom_vtk, dtype=">i4", mode="r",
                         offset=header["offset"], shape=(nz, ny, nx))

    power = read_power_polydata(power_vtk)
    groups = electrode_groups(case_json)

    face_area_m2 = spacing[0] * spacing[1]  # cubic mesh; all faces are one cell square
    face_area_cm2 = face_area_m2 * 1.0e4

    print("geometry : %s" % geom_vtk)
    print("           %d x %d x %d nodes, h = %.4f mm, origin = (%.3f, %.3f, %.3f) m"
          % (nx, ny, nz, 1e3 * spacing[0], origin[0], origin[1], origin[2]))
    print("power    : %s (%d wetted triangles)" % (power_vtk, power["ntri"]))
    print("output   : %s" % out_dir)
    print("face area: %.5f cm^2\n" % face_area_cm2)

    total_in = float(power["arrays"]["net_power_W"].sum())
    total_out = 0.0
    # Boxed so the crop branch inside the loop can add to it without a nonlocal declaration.
    cropped_w_total = [0.0]

    print("%-8s %4s %10s %12s %12s %10s %12s"
          % ("grid", "id", "faces", "area[cm2]", "net[W]", "impacts", "max[W/cm2]"))

    # Assignment is done once per BOUNDARY ID, not once per output file. The power data
    # identifies a triangle only by row_id, so two electrodes that share an id -- the
    # extraction and suppressor grids do -- are one population as far as the deposits are
    # concerned. Assigning per output file would offer every triangle to both electrodes'
    # faces and let the ones near their shared interface land in each, double-counting the
    # power there. One assignment over the union of their faces, split by z afterwards,
    # places every watt exactly once.
    by_id: dict[int, list[dict[str, Any]]] = {}
    for group in groups:
        by_id.setdefault(group["boundary_id"], []).append(group)

    for bid in sorted(by_id):
        members = by_id[bid]
        slab_zmin = min(g["slab_zmin"] for g in members)
        slab_zmax = max(g["slab_zmax"] for g in members)
        k0 = max(0, int(np.floor((slab_zmin - origin[2]) / spacing[2])) - 1)
        k1 = min(nz, int(np.ceil((slab_zmax - origin[2]) / spacing[2])) + 2)

        nodes, dirs = exposed_faces(material, bid, k0, k1)
        if nodes.shape[0] == 0:
            for group in members:
                print("%-8s %4d %10s" % (group["name"], bid, "(no faces)"))
            continue

        centers = face_centers(nodes, dirs, origin, spacing)

        # Assign over the WHOLE electrode, then crop. Cropping first would offer the outer
        # triangles no face to land on, and their power would be reported as unmatched --
        # indistinguishable from the genuine failure mode this report exists to catch.
        keys = face_half_keys(nodes, dirs)
        scalars, chan_w, unassigned, unassigned_w = assign_triangles(
            power, bid, keys, centers, origin, spacing, args.search)

        if unassigned:
            print("%-8s %4d   %d triangle(s) / %.3f W found no face within %d half-cells"
                  % ("(id %d)" % bid, bid, unassigned, unassigned_w, args.search))

        if args.crop_mm is not None:
            lim = args.crop_mm * 1e-3
            keep = (np.abs(centers[:, 0]) <= lim) & (np.abs(centers[:, 1]) <= lim)
            dropped_w = float(scalars["net_power_W"][~keep].sum())
            if dropped_w != 0.0:
                print("%-8s %4d   crop at +/-%.1f mm discards %.3f W outside it"
                      % ("(id %d)" % bid, bid, args.crop_mm, dropped_w))
                cropped_w_total[0] += dropped_w
            nodes, dirs, centers = nodes[keep], dirs[keep], centers[keep]
            scalars = {k: v[keep] for k, v in scalars.items()}
            chan_w = {k: v[keep] for k, v in chan_w.items()}
            if nodes.shape[0] == 0:
                for group in members:
                    print("%-8s %4d %10s" % (group["name"], bid, "(cropped away)"))
                continue

        # Split the faces between the electrodes sharing this id by distance to each one's
        # authored z extent, so a face on their shared interface goes to exactly one.
        if len(members) == 1:
            owner = np.zeros(nodes.shape[0], dtype=np.int32)
        else:
            gap = np.stack([
                np.maximum(np.maximum(g["zmin"] - centers[:, 2],
                                      centers[:, 2] - g["zmax"]), 0.0)
                for g in members
            ], axis=1)
            owner = np.argmin(gap, axis=1).astype(np.int32)

        for m, group in enumerate(members):
            sel = np.nonzero(owner == m)[0]
            if sel.size == 0:
                print("%-8s %4d %10s" % (group["name"], bid, "(no faces)"))
                continue

            net = scalars["net_power_W"][sel]
            density = net / face_area_cm2
            total_out += float(net.sum())

            cell_arrays: list[tuple[str, np.ndarray, str]] = [
                ("power_density_W_cm2", density, "float"),
                ("net_power_W", net, "float"),
                ("gross_power_W", scalars["gross_power_W"][sel], "float"),
                ("impacts", scalars["impacts"][sel], "int"),
                ("row_id", np.full(sel.size, bid), "int"),
                ("area_cm2", np.full(sel.size, face_area_cm2), "float"),
            ]
            for name in CHANNELS:
                if name in chan_w:
                    cell_arrays.append(
                        (name, 1.0e-2 * chan_w[name][sel] / face_area_cm2, "float"))

            out_path = os.path.join(out_dir, "%s_powermap_%s.vtk" % (tag, group["name"]))
            write_quad_polydata(
                out_path, nodes[sel], dirs[sel], origin, spacing, cell_arrays,
                "NegAccel power density on %s (net W/cm2)" % group["name"])

            wetted = int((scalars["impacts"][sel] > 0).sum())
            print("%-8s %4d %10d %12.2f %12.3f %10d %12.1f"
                  % (group["name"], bid, sel.size, sel.size * face_area_cm2,
                     float(net.sum()), int(scalars["impacts"][sel].sum()),
                     float(density.max())))
            print("%-8s %4s %10s wetted faces: %d (%.2f %% of surface)"
                  % ("", "", "", wetted, 100.0 * wetted / sel.size))

    print("\npower check: %.4f W on the grids in the input, %.4f W written out (%.4f W "
          "difference)" % (total_in, total_out, total_in - total_out))
    if cropped_w_total[0]:
        print("             of which %.4f W lies outside the +/-%.1f mm crop and was "
              "deliberately discarded" % (cropped_w_total[0], args.crop_mm))
    print("Note: the input total includes rows that are domain boundaries rather than "
          "electrodes; only solid rows are painted here.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
