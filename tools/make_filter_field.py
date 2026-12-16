#!/usr/bin/env python3
"""Build a NegAccelSimulator filter-field (.fld) file from an axial Bx profile.

Writes a field that is a pure function of z -- Bx(z), By = Bz = 0, uniform in x
and y -- which is the structure a filter field normally has, so nothing is simplified
relative to a measured map of the same kind.

WHY THE MESH IS COPIED FROM A REFERENCE FILE RATHER THAN CHOSEN
---------------------------------------------------------------
Two constraints in the code make the mesh non-negotiable, and both of them bite
at run time rather than at write time:

1. ``FieldManager`` sums the loaded fields with ``MeshVectorField::operator+=``,
   which throws "non-matching fields" unless the two meshes are identical in
   geometry mode, size, origin and step. A filter field on a finer grid than
   the other field maps of the run will not load alongside them -- the run dies.
2. IBSimu's ASCII field reader derives ONE step h, from the first two records,
   and applies it to all three axes (meshvectorfield.cpp, the
   ``geom_mode, fout, xscale, fscale, filename`` constructor). The mesh is
   therefore necessarily cubic: dx = dy = dz. "Finer in z" is not available on
   its own; refining z by 2x refines x and y too and multiplies the file size by
   8.

So the generator reads the mesh from a reference .fld and reproduces it exactly.
To genuinely refine, every field file in the run has to be regenerated together
on the same finer cubic mesh -- at h = 1 mm that is about 660 MB per file, for a
field whose smallest real feature is some 20 mm across. Resolution is not what
limits the accuracy here; the digitisation is.

ACCURACY
--------
The generator reproduces the control points in the profile CSV to the precision
of the written number -- it reports the worst deviation and will exit non-zero
if it exceeds --tolerance. That is a statement about resampling, and it is the
only part of the chain this script controls.

It is NOT a statement about agreement with whatever the control points were
read from. A profile digitised by eye off a printed figure typically carries a
few per cent, and no amount of interpolation improves that. To do better,
replace the control points with measured numbers and re-run.

Interpolation is PCHIP: it passes through every control point and, being
monotone-preserving, cannot manufacture the overshoot a natural cubic spline
would produce on the steep descent through z = 0..10 mm.

Run:
  python3 tools/make_filter_field.py \
      --profile <axial-profile>.csv \
      --reference <existing-field-map>.fld \
      --out <filter-field>.fld
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

PLOT_FACTOR = 20.0          # the figure plots 20*Bx
MT_TO_T = 1.0e-3


def read_profile(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """(z in mm, Bx in tesla) from a '# comment' + 'z_mm, 20Bx_mT' CSV."""
    rows = []
    for line in path.read_text().splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        a, b = line.split(",")[:2]
        rows.append((float(a), float(b)))
    if len(rows) < 2:
        raise SystemExit(f"{path}: need at least two control points")
    data = np.array(sorted(rows))
    if np.any(np.diff(data[:, 0]) <= 0):
        raise SystemExit(f"{path}: duplicate or non-increasing z values")
    return data[:, 0], data[:, 1] / PLOT_FACTOR * MT_TO_T


def reference_mesh(path: Path):
    """(x, y, z) node coordinates in mm, inferred the way IBSimu infers them.

    Deliberately mirrors meshvectorfield.cpp: h comes from the first two
    records, the sizes from (max-origo)/h, and the record count must match the
    product. Reproducing the C++ inference here is what guarantees the written
    file lands on the same mesh the reference does -- checking the axes some
    other way could agree while IBSimu still disagreed.
    """
    with path.open() as fh:
        first = fh.readline().split()
        second = fh.readline().split()
    if len(first) < 6:
        raise SystemExit(f"{path}: expected 6 columns, got {len(first)}")

    h = 0.0
    for b in range(3):
        if float(second[b]) != float(first[b]):
            h = abs(float(second[b]) - float(first[b]))
            break
    if h == 0.0:
        raise SystemExit(f"{path}: no coordinate step in the first two records")

    lo = np.full(3, np.inf)
    hi = np.full(3, -np.inf)
    rows = 0
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 6:
                continue
            c = np.array([float(parts[0]), float(parts[1]), float(parts[2])])
            lo = np.minimum(lo, c)
            hi = np.maximum(hi, c)
            rows += 1

    size = np.floor((hi - lo) / h + 0.5).astype(int) + 1
    if rows != int(np.prod(size)):
        raise SystemExit(f"{path}: {rows} records but mesh implies "
                         f"{size[0]}x{size[1]}x{size[2]} = {np.prod(size)}")
    axes = [lo[i] + h * np.arange(size[i]) for i in range(3)]
    return axes[0], axes[1], axes[2], h, rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    # No defaults: all three paths are required. They used to point at one particular
    # machine's input directory, which is not tracked here, so a bare invocation failed
    # with a FileNotFoundError traceback rather than telling the caller what to supply.
    ap.add_argument("--profile", type=Path, required=True,
                    help="CSV of axial control points (z, Bx) to resample")
    ap.add_argument("--reference", type=Path, required=True,
                    help="reference .fld whose mesh is copied exactly; see the note above "
                         "on why the mesh cannot simply be chosen")
    ap.add_argument("--out", type=Path, required=True,
                    help=".fld file to write")
    ap.add_argument("--tolerance", type=float, default=0.01,
                    help="max allowed |written - control point| in %% (default 0.01)")
    ap.add_argument("--figure", action="store_true",
                    help="also write a PNG of the generated profile in the paper's units")
    a = ap.parse_args(argv)

    zp, bxp = read_profile(a.profile)
    xs, ys, zs, h, rows = reference_mesh(a.reference)
    print(f"reference mesh : {a.reference.name}")
    print(f"  x {xs[0]:+.1f} .. {xs[-1]:+.1f} mm  ({xs.size} nodes)")
    print(f"  y {ys[0]:+.1f} .. {ys[-1]:+.1f} mm  ({ys.size} nodes)")
    print(f"  z {zs[0]:+.1f} .. {zs[-1]:+.1f} mm  ({zs.size} nodes)")
    print(f"  h = {h:.3f} mm, {rows:,} records\n")

    if zp[0] > zs[0] or zp[-1] < zs[-1]:
        print(f"NOTE: the profile covers z = {zp[0]:.0f}..{zp[-1]:.0f} mm but the mesh "
              f"needs {zs[0]:.0f}..{zs[-1]:.0f} mm.\n"
              "      Outside the profile the end value is held flat rather than "
              "extrapolated, which keeps\n      a digitised curve from running away "
              "where there is no data behind it.")
    bx_of_z = PchipInterpolator(zp, bxp, extrapolate=False)
    bz = bx_of_z(np.clip(zs, zp[0], zp[-1]))

    # One z-block is written per (x, y) node and every block is identical, so the
    # value text is formatted once -- 286 strings instead of 1.3 million.
    tail = [f"{z:.1f} {b:.9e} 0.000000000e+00 0.000000000e+00\n"
            for z, b in zip(zs, bz)]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w") as fh:
        for x in xs:
            px = f"{x:.1f} "
            for y in ys:
                pxy = px + f"{y:.1f} "
                fh.write("".join(pxy + t for t in tail))

    size_mb = a.out.stat().st_size / 1024**2
    print(f"written: {a.out}  ({size_mb:.1f} MB)")

    # --- verify by reading the file back the way IBSimu would -----------------
    vx, vy, vz, vh, vrows = reference_mesh(a.out)
    ok = (vx.size == xs.size and vy.size == ys.size and vz.size == zs.size
          and abs(vh - h) < 1e-9 and vrows == rows)
    print(f"mesh matches the reference : {'YES' if ok else 'NO'}")
    if not ok:
        return 2

    got = np.loadtxt(a.out, usecols=(2, 3), max_rows=zs.size)
    check = np.interp(zp, got[:, 0], got[:, 1])
    nz = np.abs(bxp) > 0
    dev = 100.0 * np.abs(check[nz] - bxp[nz]) / np.abs(bxp[nz])
    worst = int(np.argmax(dev))
    print(f"control points reproduced  : worst {dev.max():.2e} %  "
          f"(at z = {zp[nz][worst]:.0f} mm)")

    integral = np.trapz(bz, zs * 1e-3)
    print(f"\nint Bx dz over the mesh    : {integral:+.4e} T.m")
    print(f"peak |Bx|                  : {np.abs(bz).max() * 1e3:.3f} mT "
          f"({np.abs(bz).max() * 1e3 * PLOT_FACTOR:.1f} mT as the figure plots it)")

    if a.figure:
        draw_check(a.out, zp, bxp, zs, bz, a.reference)

    if dev.max() > a.tolerance:
        print(f"\nFAIL: resampling deviation exceeds --tolerance {a.tolerance} %")
        return 1
    return 0


def draw_check(out, zp, bxp, zs, bz, existing):
    """Plot the generated profile in the figure's own units, 20*Bx in mT."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
    INK, INK2, GRIDC, SURFACE, BAND = "#191919", "#666666", "#dadada", "#ffffff", "#d9d9d9"
    GRIDS = [("EG", 15, 32), ("AG1", 120, 137), ("AG2", 225, 242),
             ("AG3", 330, 347), ("AG4", 435, 452), ("GG", 540, 557)]
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Nimbus Roman", "Times New Roman", "DejaVu Serif"],
        "font.size": 9.0, "axes.edgecolor": INK2, "axes.linewidth": 0.8,
        "xtick.color": INK2, "ytick.color": INK2,
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE})

    fig, ax = plt.subplots(figsize=(6.6, 4.3))
    for name, z0, z1 in GRIDS:
        ax.axvspan(z0, z1, color=BAND, lw=0, zorder=0)
        ax.text(0.5 * (z0 + z1), -70, name, ha="center", va="bottom",
                fontsize=8.0, color=INK, rotation=90)

    ax.plot(zs, bz * 1e3 * PLOT_FACTOR, color=BLUE, lw=2.0, zorder=3,
            label="generated field, on the 2 mm mesh")
    ax.plot(zp, bxp * 1e3 * PLOT_FACTOR, "o", color=ORANGE, ms=5, zorder=4,
            mec=SURFACE, mew=1.0, label="control points read off the paper")
    if existing.exists():
        ref = np.loadtxt(existing, max_rows=286, usecols=(2, 3))
        ax.plot(ref[:, 0], ref[:, 1] * 1e3 * PLOT_FACTOR, color=AQUA, lw=1.6,
                ls=(0, (5, 3)), zorder=2, label="reference field map")

    ax.axhline(0, color=INK2, lw=0.9, zorder=1)
    ax.set_xlabel("z  [mm]", color=INK2)
    ax.set_ylabel("20 B$_x$  [mT]   — the figure's own units", color=INK2)
    ax.set_xlim(-5, 600)
    ax.set_ylim(-80, 80)
    ax.set_title("Filter field written for the code, against the paper figure",
                 color=INK, loc="left", pad=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(color=GRIDC, lw=0.7)
    ax.legend(frameon=False, fontsize=8.3, loc="upper right", labelcolor=INK)

    fig.subplots_adjust(left=0.105, right=0.985, top=0.925, bottom=0.115)
    png = out.with_name(out.stem + "_check.png")
    fig.savefig(png, dpi=300)
    plt.close(fig)
    print(f"check figure: {png}")


if __name__ == "__main__":
    sys.exit(main())
