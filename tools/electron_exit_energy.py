#!/usr/bin/env python3
"""Per-beamlet energy spectrum of the electrons leaving the accelerator.

Reads the exit-plane dump a finished case writes to
``<case>/Summary/<case>final_map_outside.txt`` (or the ``.npy`` beside it, when
the case set ``diagnostics.planes.emitterExportFormat``), keeps the electrons,
assigns each one to a beamlet, and writes a text table plus a small-multiple
histogram.

Three things about that file drive the implementation:

* The mass and charge columns are not SI: they are in unified atomic mass units
  and in units of the elementary charge (an electron reads ``0.000549`` and
  ``-1.000000``), because IBSimu's DIAG_MASS is ``p.m()/MASS_U`` and DIAG_CHARGE
  is ``p.q()/CHARGE_E``. Species are therefore selected on those two numbers
  directly. Files written before Dec 2026 carry a header that calls them
  ``m[kg] q[C]``, which they have never been.
* **The current column is only trustworthy in files written after Dec 2026.**
  It used to be written with ``%f``, six decimals, against a macroparticle
  current of order 1e-7 to 1e-6 A: every H- row truncated to ``-0.000000`` and
  every electron row to one digit or zero. The writer now uses nine-decimal
  scientific. This script still ignores the column and takes weights from the
  species total in the run's own ``<case>_E_grid_power_summary.txt``, shared
  equally over the macroparticles found here -- see ``--help`` on the
  uniform-weight assumption -- so that it reads old and new dumps alike. Using
  the per-particle currents is now possible and would be better; it is a change
  to the weighting, so it has not been made here silently.
* Electrons leave the grounded grid at a few hundred keV, where gamma is about
  1.6: the non-relativistic kinetic energy is ~50% low. The relativistic form is
  used, and the result is cross-checked against the power the run reports.

Beamlet assignment is by nearest source centre, read from the runtime JSON so no
lattice is hardcoded. That is sound for these cases because the electrons arrive
in clumps separated by deep minima at the half-pitch boundaries; the script
prints the fraction landing beyond half a pitch from any centre so the
assumption stays visible rather than assumed.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

# CODATA 2018, the values IBSimu itself uses for these conversions.
U_KG = 1.66053906660e-27
C_M_S = 299792458.0
QE_C = 1.602176634e-19
ME_U = 5.48579909065e-4


def _case_paths(case_dir: Path) -> tuple[Path, Path, Path]:
    tag = case_dir.name
    summary = case_dir / "Summary"
    return (
        summary / f"{tag}final_map_outside.txt",
        summary / f"{tag}_E_grid_power_summary.txt",
        case_dir / f"{tag}.json",
    )


def _binary_twin(path: Path) -> Path:
    """The .npy a case writes when emitterExportFormat is binary or both."""
    return path.with_suffix(".npy") if path.suffix == ".txt" else Path(str(path) + ".npy")


def read_exit_dump(path: Path) -> np.ndarray:
    """The dump as a plain (N, 9) float array, from either the text or the .npy form.

    Prefers the text file when both exist, so that a case written with "both" reads
    the same way it always did. The .npy is a structured array -- named columns,
    float64, exact -- and is flattened here to keep one array shape downstream.
    """
    if path.exists():
        return np.loadtxt(path)
    binary = _binary_twin(path)
    if binary.exists():
        table = np.load(binary)
        if table.dtype.names is None:
            return np.atleast_2d(table)
        return np.column_stack([table[name] for name in table.dtype.names])
    raise SystemExit(f"exit-plane dump not found: {path} (nor {binary})")


def exit_plane_z(path: Path) -> float | None:
    """The z the dump was taken at, as the file itself states it.

    The .npy carries no header, but its third column is that same z for every
    particle, which is where the value comes from in that case.
    """
    if not path.exists():
        binary = _binary_twin(path)
        if not binary.exists():
            return None
        table = np.load(binary)
        if len(table) == 0:
            return None
        return float(table["z"][0] if table.dtype.names else table[0][2])
    with path.open() as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            if "saved at z" in line:
                for token in line.replace("=", " ").split():
                    try:
                        return float(token)
                    except ValueError:
                        continue
    return None


def reported_electron_exit(path: Path) -> tuple[float, int, float] | None:
    """Current, count and power on the z-max surface for the electron species.

    Row id 6 is z-max in the grid-power tables. Returns None when the file is
    absent so the caller can fall back to unweighted counts rather than invent a
    normalisation.
    """
    if not path.exists():
        return None
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) >= 6 and parts[0] == "6":
            return float(parts[2]), int(parts[3]), float(parts[1])
    return None


def beamlet_centres(runtime_json: Path) -> np.ndarray:
    """Source centres in metres, (n, 2), ordered by y then x."""
    spec = json.loads(runtime_json.read_text())
    centres = []
    for source in spec.get("particleSources", []):
        block = source.get("uniform") or source.get("cylindrical") or {}
        centre = block.get("centerMeters")
        if centre is None:
            continue
        centres.append((float(centre[0]), float(centre[1])))
    if not centres:
        raise SystemExit(f"no particle-source centres found in {runtime_json}")
    unique = sorted(set(centres), key=lambda c: (round(c[1], 9), round(c[0], 9)))
    return np.asarray(unique, dtype=float)


def kinetic_energy_ev(velocity: np.ndarray, mass_u: np.ndarray) -> np.ndarray:
    """Relativistic kinetic energy in eV.

    beta is clipped just below 1 so a rounding artifact in the dump cannot
    produce a divide-by-zero; at the energies here beta tops out near 0.93, so
    the clip never binds on real data.
    """
    speed = np.linalg.norm(velocity, axis=1)
    beta_sq = np.clip((speed / C_M_S) ** 2, 0.0, 1.0 - 1e-15)
    gamma = 1.0 / np.sqrt(1.0 - beta_sq)
    return (gamma - 1.0) * mass_u * U_KG * C_M_S**2 / QE_C


def assign_beamlets(xy: np.ndarray, centres: np.ndarray) -> np.ndarray:
    distance = np.linalg.norm(xy[:, None, :] - centres[None, :, :], axis=2)
    return np.argmin(distance, axis=1)


def lattice_pitch(centres: np.ndarray) -> tuple[float, float]:
    """Smallest non-zero spacing along each axis; 0 when an axis has one row."""
    pitch = []
    for axis in (0, 1):
        values = np.unique(np.round(centres[:, axis], 9))
        gaps = np.diff(values)
        pitch.append(float(gaps.min()) if gaps.size else 0.0)
    return pitch[0], pitch[1]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("case_dir", type=Path, nargs="+",
                        help="finished case output directory")
    parser.add_argument("--bins", type=int, default=40,
                        help="histogram bins across the common energy range (default 40)")
    parser.add_argument("--outdir", type=Path, default=Path("."),
                        help="where the .txt and .png go (default: working directory)")
    args = parser.parse_args(argv)

    for case_dir in args.case_dir:
        process(case_dir, args.bins, args.outdir)
    return 0


def process(case_dir: Path, bins: int, outdir: Path) -> None:
    case_dir = case_dir.resolve()
    tag = case_dir.name
    dump_path, e_summary_path, runtime_json = _case_paths(case_dir)

    data = read_exit_dump(dump_path)
    z_plane = exit_plane_z(dump_path)
    mass_u = data[:, 7]
    charge_e = data[:, 8]
    is_electron = (np.abs(mass_u - ME_U) < 1.0e-6) & (charge_e < -0.5)
    if not is_electron.any():
        raise SystemExit(f"no electrons in {dump_path}")

    xy = data[is_electron, 0:2]
    # Use the exact electron mass, not the dump's mass column: the column is
    # printed with six decimals, so it reads 0.000549 u against a true
    # 0.00054858 u, i.e. 0.077% high, and that bias would land on every energy.
    # The column is still what selects the species above, where six decimals is
    # ample to tell an electron from an H-.
    energy_ev = kinetic_energy_ev(data[is_electron, 3:6],
                                  np.full(int(is_electron.sum()), ME_U))
    energy_kev = energy_ev / 1.0e3

    centres = beamlet_centres(runtime_json)
    index = assign_beamlets(xy, centres)
    pitch_x, pitch_y = lattice_pitch(centres)

    # How many electrons landed further than half a pitch from the centre they
    # were assigned to. These are genuinely between beamlets, and a reader should
    # know the share before trusting a per-beamlet split.
    half_pitch = 0.5 * max(pitch_x, pitch_y) if max(pitch_x, pitch_y) > 0 else np.inf
    offset = np.linalg.norm(xy - centres[index], axis=1)
    stray = int((offset > half_pitch).sum())

    reported = reported_electron_exit(e_summary_path)
    if reported is not None:
        total_current_a, reported_count, reported_power_w = reported
        weight_a = abs(total_current_a) / len(energy_kev)
    else:
        total_current_a = reported_count = reported_power_w = None
        weight_a = None

    txt_path = outdir / f"{tag}_electron_exit_energy.txt"
    write_table(txt_path, tag, dump_path, z_plane, centres, index, energy_kev, xy,
                weight_a, total_current_a, reported_count, reported_power_w,
                stray, half_pitch, pitch_x, pitch_y)

    png_path = outdir / f"{tag}_electron_exit_energy.png"
    plot(png_path, tag, centres, index, energy_kev, bins, weight_a, z_plane)

    print(f"{tag}: {len(energy_kev)} electrons -> {txt_path.name}, {png_path.name}")


def write_table(path, tag, dump_path, z_plane, centres, index, energy_kev, xy,
                weight_a, total_current_a, reported_count, reported_power_w,
                stray, half_pitch, pitch_x, pitch_y) -> None:
    n_total = len(energy_kev)
    lines = []
    add = lines.append

    add(f"# Electron exit-energy spectrum, per beamlet")
    add(f"# case                : {tag}")
    add(f"# source              : {dump_path}")
    if z_plane is not None:
        add(f"# exit plane          : z = {z_plane:g} m")
    add(f"# electrons found     : {n_total}")
    add(f"# beamlets            : {len(centres)}  "
        f"(pitch x = {1e3*pitch_x:g} mm, y = {1e3*pitch_y:g} mm)")
    add("#")
    add("# Energy is the RELATIVISTIC kinetic energy (gamma-1)mc^2. These electrons")
    add("# reach several hundred keV, where the non-relativistic formula is ~50% low.")
    add("#")
    if total_current_a is not None:
        add(f"# Weighting: the per-particle current column of the source file is written")
        add(f"# with only six decimals, so it truncates to zero and is unusable. Each")
        add(f"# macroparticle is instead given an equal share of the electron current the")
        add(f"# run reports on its z-max surface:")
        add(f"#     total electron current = {1e3*abs(total_current_a):.6f} mA"
            f"  over {reported_count} particles in the run's own tally")
        add(f"#     weight per macroparticle = {weight_a:.6e} A")
        add(f"# Cross-check: mean energy x total current = "
            f"{1e-0*abs(total_current_a)*energy_kev.mean()*1e3:.1f} W,"
            f" run reports {reported_power_w:.1f} W")
        add("# The equal-share assumption is NOT exact: if the code gives secondaries")
        add("# unequal weights, the current column would have shown it. Treat the count")
        add("# columns as exact and the mA columns as scaled counts.")
    else:
        add("# No electron grid-power summary found: counts only, no current weighting.")
    add("#")
    add(f"# Beamlet assignment: nearest source centre. {stray} of {n_total} electrons")
    add(f"# ({100.0*stray/n_total:.2f}%) landed further than half a pitch "
        f"({1e3*half_pitch:g} mm) from")
    add("# the centre they were assigned to.")
    add("#")
    add("# ---------------------------------------------------------------------------")
    add("# PER-BEAMLET SUMMARY")
    add("# ---------------------------------------------------------------------------")
    header = ("# id  x[mm]   y[mm]      n   I[mA]   mean    med     std     min     max"
              "     p05     p25     p75     p95   [keV]")
    add(header)
    for i, (cx, cy) in enumerate(centres):
        sel = index == i
        n = int(sel.sum())
        if n == 0:
            add(f"{i:4d} {1e3*cx:7.1f} {1e3*cy:7.1f} {0:6d}"
                + "       -" * 10)
            continue
        e = energy_kev[sel]
        current_ma = 1e3 * weight_a * n if weight_a is not None else float("nan")
        p05, p25, p75, p95 = np.percentile(e, [5, 25, 75, 95])
        add(f"{i:4d} {1e3*cx:7.1f} {1e3*cy:7.1f} {n:6d} {current_ma:7.4f} "
            f"{e.mean():7.1f} {np.median(e):7.1f} {e.std():7.1f} {e.min():7.1f} "
            f"{e.max():7.1f} {p05:7.1f} {p25:7.1f} {p75:7.1f} {p95:7.1f}")
    e = energy_kev
    total_ma = 1e3 * weight_a * n_total if weight_a is not None else float("nan")
    p05, p25, p75, p95 = np.percentile(e, [5, 25, 75, 95])
    add(f"# all    -       - {n_total:6d} {total_ma:7.4f} "
        f"{e.mean():7.1f} {np.median(e):7.1f} {e.std():7.1f} {e.min():7.1f} "
        f"{e.max():7.1f} {p05:7.1f} {p25:7.1f} {p75:7.1f} {p95:7.1f}")
    add("#")
    add("# ---------------------------------------------------------------------------")
    add("# PER-ELECTRON RECORDS   (one row per macroparticle, for your own binning)")
    add("# ---------------------------------------------------------------------------")
    add("# beamlet  x_mm       y_mm       E_keV")
    order = np.lexsort((energy_kev, index))
    for k in order:
        add(f"{index[k]:7d} {1e3*xy[k,0]:10.4f} {1e3*xy[k,1]:10.4f} {energy_kev[k]:11.4f}")

    path.write_text("\n".join(lines) + "\n")


def plot(path, tag, centres, index, energy_kev, bins, weight_a, z_plane) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Validated categorical slots 1-3 (dataviz reference palette). Small multiples
    # use the all-pairs pairlist, where only the first three slots clear the
    # separation floors, so rows -- not beamlets -- carry the colour.
    SERIES = ["#257de0", "#f47230", "#00b894"]
    TEXT_PRIMARY = "#191919"
    TEXT_SECONDARY = "#666666"
    GRID = "#e6e6e6"

    ys = sorted({round(c[1], 9) for c in centres}, reverse=True)   # top row first
    xs = sorted({round(c[0], 9) for c in centres})
    n_rows, n_cols = len(ys), len(xs)

    edges = np.linspace(0.0, energy_kev.max(), bins + 1)
    weights = None if weight_a is None else np.full(len(energy_kev), 1e3 * weight_a)

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(3.0 * n_cols, 2.5 * n_rows),
                             sharex=True, sharey=True, squeeze=False)
    fig.patch.set_facecolor("white")

    peak = 0.0
    for i, (cx, cy) in enumerate(centres):
        r = ys.index(round(cy, 9))
        c = xs.index(round(cx, 9))
        ax = axes[r][c]
        sel = index == i
        colour = SERIES[r % len(SERIES)]
        w = None if weights is None else weights[sel]
        counts, _, _ = ax.hist(energy_kev[sel], bins=edges, weights=w,
                               color=colour, edgecolor="white", linewidth=0.4)
        peak = max(peak, counts.max() if len(counts) else 0.0)

        e = energy_kev[sel]
        label = f"x={1e3*cx:+.0f}  y={1e3*cy:+.0f} mm"
        stats = (f"n={sel.sum()}\nmed={np.median(e):.0f} keV" if sel.sum()
                 else "no electrons")
        ax.set_title(label, fontsize=9, color=TEXT_PRIMARY, pad=4)
        ax.text(0.96, 0.92, stats, transform=ax.transAxes, ha="right", va="top",
                fontsize=8, color=TEXT_SECONDARY, linespacing=1.3)
        ax.grid(True, axis="y", color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(GRID)
        ax.tick_params(colors=TEXT_SECONDARY, labelsize=8, length=3)

    for r in range(n_rows):
        axes[r][0].set_ylabel("current [mA]" if weights is not None else "electrons",
                              fontsize=9, color=TEXT_SECONDARY)
    for c in range(n_cols):
        axes[-1][c].set_xlabel("electron energy [keV]", fontsize=9, color=TEXT_SECONDARY)

    if n_rows > 1:
        handles = [plt.Rectangle((0, 0), 1, 1, color=SERIES[r % len(SERIES)])
                   for r in range(n_rows)]
        fig.legend(handles, [f"row y = {1e3*y:+.0f} mm" for y in ys],
                   loc="lower center", ncol=n_rows, frameon=False, fontsize=9,
                   bbox_to_anchor=(0.5, -0.01), labelcolor=TEXT_SECONDARY)

    plane = f" at z = {z_plane:g} m" if z_plane is not None else ""
    fig.suptitle(f"Electron energy leaving the accelerator{plane}, per beamlet\n{tag}",
                 fontsize=11, color=TEXT_PRIMARY, y=0.995)
    fig.tight_layout(rect=(0, 0.03 if n_rows > 1 else 0.0, 1, 0.97))
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
