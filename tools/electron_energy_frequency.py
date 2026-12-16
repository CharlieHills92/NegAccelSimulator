#!/usr/bin/env python3
"""Energy frequency distribution of the electrons leaving the accelerator.

Companion to ``electron_exit_energy.py``. That script splits the exit-plane
electrons by beamlet and reports per-beamlet statistics; this one answers the
other question -- how many electrons carry each energy -- and writes the
spectrum as a counts-per-energy table plus a plot.

Why the table is binned rather than a list of distinct values
-------------------------------------------------------------
The exit dump stores velocity components with ``%f``, i.e. six decimals on a
number of order 1e8 m/s, so the energy of each macroparticle is resolved to far
better than one part in 1e9. In the MITICA cases every electron therefore has
its own energy: 13201 distinct values among 13206 electrons in the 5x1 run,
17881 among 17894 in the 5x3 run. A literal "unique energy, count" table would
be one row per particle with a count of 1 in every row and would carry no
information about the shape of the spectrum.

The spectrum is instead quantised to a fixed energy resolution (``--bin-kev``,
1 keV by default) and the electrons in each bin counted. That *is* the
frequency distribution: read the bin centre as the energy value and the count as
the number of electrons carrying it to within the stated resolution. Only
non-empty bins are written, so the table is literally "the energy values that
occur, and how many electrons occur at each".

Counts are exact. The current columns are derived: the per-particle current
column of the dump truncates to zero at six decimals and is unusable, so the
electron current the run reports on its z-max surface is shared equally over the
macroparticles found here. Trust the counts; treat the mA columns as scaled
counts.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from electron_exit_energy import (  # noqa: E402
    ME_U,
    _case_paths,
    assign_beamlets,
    beamlet_centres,
    exit_plane_z,
    kinetic_energy_ev,
    read_exit_dump,
    reported_electron_exit,
)

# Validated categorical slots 1 and 2 of the dataviz reference palette. Two
# series is the most this figure ever shows, and the pair clears the all-pairs
# separation floors in both light and dark mode.
# Half-width used to decide whether an electron belongs to a line rather than to
# the continuum under it. The lines are a few bins wide at 1 keV resolution, so
# 2 keV captures a line without reaching into its neighbours 174 keV away.
LINE_WIDTH_KEV = 2.0

SERIES = ["#257de0", "#f47230"]
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
GRID = "#e6e6e6"
AXIS = "#c2c2c2"


def grid_potentials(runtime_json: Path) -> list[tuple[str, float]]:
    """Named Dirichlet electrodes and their potentials, most positive first.

    These set where the line spectrum sits: an electron released at rest on the
    electrode held at V arrives at the grounded grid with (V_GG - V) of kinetic
    energy, because the rest of the column is what it still has to fall through.
    """
    spec = json.loads(runtime_json.read_text())
    electrodes = []
    for entry in spec.get("boundaryConditions", {}).get("boundaries", []):
        if entry.get("conditionType") != "dirichlet":
            continue
        name = str(entry.get("name", ""))
        if name.lower().startswith(("x-", "y-", "z-")):
            continue
        electrodes.append((name, float(entry.get("value", 0.0))))
    return sorted(electrodes, key=lambda e: -e[1])


def load_case(case_dir: Path) -> dict:
    """Electron energies, beamlet index and weighting for one finished case."""
    case_dir = case_dir.resolve()
    tag = case_dir.name
    dump_path, e_summary_path, runtime_json = _case_paths(case_dir)

    data = read_exit_dump(dump_path)
    mass_u = data[:, 7]
    charge_e = data[:, 8]
    is_electron = (np.abs(mass_u - ME_U) < 1.0e-6) & (charge_e < -0.5)
    if not is_electron.any():
        raise SystemExit(f"no electrons in {dump_path}")

    # The dump's mass column is printed with six decimals (0.000549 u against a
    # true 0.00054858 u, 0.077% high), so the exact mass is used for the energy
    # while the column is left to do what it is precise enough for: picking out
    # the species. Without this the whole spectrum shifts up by 0.077% and the
    # lines no longer sit on the grid voltages exactly.
    energy_kev = kinetic_energy_ev(data[is_electron, 3:6],
                                   np.full(int(is_electron.sum()), ME_U)) / 1.0e3
    centres = beamlet_centres(runtime_json)
    index = assign_beamlets(data[is_electron, 0:2], centres)

    reported = reported_electron_exit(e_summary_path)
    if reported is not None:
        total_current_a, reported_count, reported_power_w = reported
        weight_a = abs(total_current_a) / energy_kev.size
    else:
        total_current_a = reported_count = reported_power_w = weight_a = None

    return {
        "tag": tag,
        "dump_path": dump_path,
        "z_plane": exit_plane_z(dump_path),
        "energy_kev": energy_kev,
        "index": index,
        "centres": centres,
        "electrodes": grid_potentials(runtime_json),
        "weight_a": weight_a,
        "total_current_a": total_current_a,
        "reported_count": reported_count,
        "reported_power_w": reported_power_w,
    }


def spectrum(energy_kev: np.ndarray, index: np.ndarray, n_beamlets: int,
             bin_kev: float) -> dict:
    """Counts per energy bin, total and per beamlet. Empty bins are dropped.

    Bins are *centred* on multiples of ``bin_kev``, so bin k spans
    (k-0.5)*bin_kev to (k+0.5)*bin_kev and its reported value is exactly
    k*bin_kev. That is deliberate: the spectrum's lines sit on whole keV (the
    grid voltages are whole kV), so edges on whole keV would split every line
    across two neighbouring bins and halve the count the table reports for it.
    """
    n_bins = int(np.round(energy_kev.max() / bin_kev)) + 1
    edges = (np.arange(n_bins + 1, dtype=float) - 0.5) * bin_kev
    which = np.clip(np.round(energy_kev / bin_kev).astype(int), 0, n_bins - 1)

    total = np.bincount(which, minlength=n_bins)
    per_beamlet = np.zeros((n_bins, n_beamlets), dtype=int)
    for b in range(n_beamlets):
        sel = index == b
        per_beamlet[:, b] = np.bincount(which[sel], minlength=n_bins)

    occupied = np.flatnonzero(total > 0)
    return {
        "edges": edges,
        "bin_index": occupied,
        "lo": edges[occupied],
        "hi": edges[occupied + 1],
        "centre": occupied.astype(float) * bin_kev,
        "count": total[occupied],
        "per_beamlet": per_beamlet[occupied, :],
        "all_counts": total,
        "n_bins": n_bins,
    }


def write_table(path: Path, case: dict, spec: dict, bin_kev: float) -> None:
    energy_kev = case["energy_kev"]
    n_total = energy_kev.size
    counts = spec["count"]
    centres = case["centres"]
    weight_a = case["weight_a"]

    lines = []
    add = lines.append

    add("# Electron energy frequency distribution at the exit plane")
    add(f"# case                : {case['tag']}")
    add(f"# source              : {case['dump_path']}")
    if case["z_plane"] is not None:
        add(f"# exit plane          : z = {case['z_plane']:g} m")
    add(f"# electrons found     : {n_total}")
    add(f"# energy range        : {energy_kev.min():.4f} to {energy_kev.max():.4f} keV")
    add(f"# energy resolution   : {bin_kev:g} keV per bin")
    add(f"# distinct values     : {np.unique(energy_kev).size} at full float precision,"
        f" {counts.size} at {bin_kev:g} keV")
    add("#")
    add("# Energy is the RELATIVISTIC kinetic energy (gamma-1)mc^2. These electrons")
    add("# reach ~870 keV, where the non-relativistic formula is about 50% low.")
    add("#")
    add("# WHY THE TABLE IS BINNED. The dump stores velocities to six decimals on a")
    add("# number of order 1e8 m/s, so each macroparticle gets its own energy: at full")
    add(f"# precision {np.unique(energy_kev).size} of the {n_total} electrons have a")
    add("# distinct value, i.e. a literal unique-value table would read 1 in every row.")
    add(f"# The spectrum below is therefore quantised to {bin_kev:g} keV. Read the bin")
    add("# centre as the energy value and the count as the number of electrons carrying")
    add("# it to within that resolution. Bins with zero electrons are omitted.")
    add("#")
    if weight_a is not None:
        add("# Weighting: the per-particle current column of the dump truncates to zero at")
        add("# six decimals, so it is unusable. Each macroparticle instead carries an equal")
        add("# share of the electron current the run reports on its z-max surface:")
        add(f"#     total electron current  = {1e3*abs(case['total_current_a']):.6f} mA"
            f"  over {case['reported_count']} particles in the run's own tally")
        add(f"#     weight per macroparticle = {weight_a:.6e} A")
        add(f"# Cross-check: mean energy x total current = "
            f"{abs(case['total_current_a'])*energy_kev.mean()*1e3:.1f} W,"
            f" run reports {case['reported_power_w']:.1f} W")
        add("# COUNTS ARE EXACT; the mA columns are scaled counts, not an independent")
        add("# measurement.")
    else:
        add("# No electron grid-power summary found: counts only, no current weighting.")
    add("#")

    # Distribution shape, so the table is readable without replotting it.
    p = np.percentile(energy_kev, [5, 25, 50, 75, 95])
    peak = spec["centre"][int(np.argmax(counts))]
    add("# ---------------------------------------------------------------------------")
    add("# SHAPE OF THE SPECTRUM  [keV]")
    add("# ---------------------------------------------------------------------------")
    add(f"#   mean   {energy_kev.mean():9.2f}     p05  {p[0]:9.2f}     p75  {p[3]:9.2f}")
    add(f"#   median {p[2]:9.2f}     p25  {p[1]:9.2f}     p95  {p[4]:9.2f}")
    add(f"#   std    {energy_kev.std():9.2f}     min  {energy_kev.min():9.4f}"
        f"     max  {energy_kev.max():9.2f}")
    add(f"#   most populated bin: {peak:.1f} keV with {counts.max()} electrons")
    add("#")

    electrodes = case["electrodes"]
    if electrodes:
        v_max = electrodes[0][1]
        add("# ---------------------------------------------------------------------------")
        add("# LINE SPECTRUM: WHERE THE SPIKES COME FROM")
        add("# ---------------------------------------------------------------------------")
        add("# The distribution is not smooth. It is a set of sharp lines sitting on a")
        add("# broad continuum, and the lines are not numerical noise -- each one is a")
        add("# birthplace. An electron released at rest on the electrode held at V still")
        add(f"# has to fall through ({v_max/1e3:.0f} kV - V), so it arrives here with exactly")
        add("# that much kinetic energy. Electrons created in the gas part-way down a gap")
        add("# start at an intermediate potential and fill in the continuum between lines.")
        add("#")
        add(f"#   electrode      V [kV]   line [keV]   electrons within +-{LINE_WIDTH_KEV:g} keV    %")
        in_lines = 0
        for name, volts in electrodes:
            line_kev = (v_max - volts) / 1.0e3
            n = int((np.abs(energy_kev - line_kev) < LINE_WIDTH_KEV).sum())
            in_lines += n
            add(f"#   {name:<10s} {volts/1e3:9.1f} {line_kev:11.1f} {n:16d} {100.0*n/n_total:8.2f}")
        add(f"#   lines together {in_lines:33d} {100.0*in_lines/n_total:8.2f}")
        add(f"#   continuum      {n_total-in_lines:33d} "
            f"{100.0*(n_total-in_lines)/n_total:8.2f}")
        add("#")
    add("# ---------------------------------------------------------------------------")
    add("# FREQUENCY DISTRIBUTION  (all beamlets together)")
    add("# ---------------------------------------------------------------------------")
    add("#   E_keV     E_lo      E_hi      count    frac_%    cum_%     I_mA")
    cumulative = np.cumsum(counts)
    for k in range(counts.size):
        current_ma = 1e3 * weight_a * counts[k] if weight_a is not None else float("nan")
        add(f"{spec['centre'][k]:9.2f} {spec['lo'][k]:9.2f} {spec['hi'][k]:9.2f}"
            f" {counts[k]:8d} {100.0*counts[k]/n_total:9.4f}"
            f" {100.0*cumulative[k]/n_total:8.3f} {current_ma:10.6f}")
    add("#")
    add("# ---------------------------------------------------------------------------")
    add("# SAME DISTRIBUTION SPLIT BY BEAMLET  (counts; columns are b0..bN below)")
    add("# ---------------------------------------------------------------------------")
    for i, (cx, cy) in enumerate(centres):
        add(f"#   b{i:<3d} centre x = {1e3*cx:+7.1f} mm, y = {1e3*cy:+7.1f} mm,"
            f"  {int((case['index'] == i).sum()):6d} electrons")
    add("#   E_lo and E_hi are repeated here so this section can be loaded on its own")
    add("#   without being confused with the one above; the row sums to 'total'.")
    add("#   E_keV     E_lo      E_hi    total "
        + " ".join(f"{'b'+str(i):>7s}" for i in range(len(centres))))
    for k in range(counts.size):
        add(f"{spec['centre'][k]:9.2f} {spec['lo'][k]:9.2f} {spec['hi'][k]:9.2f}"
            f" {counts[k]:7d} "
            + " ".join(f"{v:7d}" for v in spec["per_beamlet"][k, :]))

    path.write_text("\n".join(lines) + "\n")


def _style(ax) -> None:
    ax.grid(True, axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
    ax.tick_params(colors=TEXT_SECONDARY, labelsize=9, length=3)


def plot_case(path: Path, case: dict, spec: dict, bin_kev: float) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    energy_kev = case["energy_kev"]
    edges = spec["edges"]
    counts = spec["all_counts"]
    colour = SERIES[0]

    fig, (ax_lin, ax_log) = plt.subplots(2, 1, figsize=(9.0, 7.0), sharex=True)
    fig.patch.set_facecolor("white")

    for ax in (ax_lin, ax_log):
        ax.stairs(counts, edges, fill=True, color=colour, linewidth=0.0)
        _style(ax)

    peak_e = float(np.argmax(counts)) * bin_kev
    peak_k = int(np.argmax(counts))
    median = float(np.median(energy_kev))

    # Two direct labels, not a number on every bar: where the spectrum peaks and
    # where half the electrons sit. Both in text ink, never the series colour.
    ax_lin.annotate(f"peak  {peak_e:.0f} keV\n{counts[peak_k]} electrons",
                    xy=(peak_e, counts[peak_k]), xytext=(14, -4),
                    textcoords="offset points", fontsize=9, color=TEXT_PRIMARY,
                    va="top", linespacing=1.3)
    for ax in (ax_lin, ax_log):
        ax.axvline(median, color=TEXT_SECONDARY, linewidth=1.0, linestyle=(0, (4, 3)))
    ax_lin.annotate(f"median {median:.0f} keV", xy=(median, 1.0),
                    xycoords=("data", "axes fraction"), xytext=(6, -12),
                    textcoords="offset points", fontsize=9, color=TEXT_SECONDARY)

    ax_log.set_yscale("log")
    ax_log.set_ylim(bottom=0.7)

    # Name the lines on the log panel, where they are all visible. The tick marks
    # go along the top so they never sit on the data.
    electrodes = case["electrodes"]
    if electrodes:
        v_max = electrodes[0][1]
        for name, volts in electrodes:
            line_kev = (v_max - volts) / 1.0e3
            if not (0.0 <= line_kev <= edges[-1]):
                continue
            # Only label a line that actually has electrons in it: PG sits 8 keV
            # from EG and is always empty here, so labelling it would just
            # collide with EG's label and name a line that is not there.
            if (np.abs(energy_kev - line_kev) < LINE_WIDTH_KEV).sum() == 0:
                continue
            # A line at either end of the axis would hang off it if centred.
            frac = line_kev / edges[-1]
            align = "left" if frac < 0.05 else ("right" if frac > 0.95 else "center")
            ax_log.annotate(f"born at\n{name}", xy=(line_kev, 1.0),
                            xycoords=("data", "axes fraction"),
                            xytext=(0, -2), textcoords="offset points",
                            ha=align, va="top", fontsize=8,
                            color=TEXT_SECONDARY, linespacing=1.2)
        # Headroom for the labels, but not so much that another decade tick
        # appears and collides with them.
        ax_log.set_ylim(top=ax_log.get_ylim()[1] * 4.0)

    ax_lin.set_ylabel(f"electrons per {bin_kev:g} keV", fontsize=10, color=TEXT_SECONDARY)
    ax_log.set_ylabel(f"electrons per {bin_kev:g} keV  (log)", fontsize=10,
                      color=TEXT_SECONDARY)
    ax_log.set_xlabel("electron kinetic energy at the exit plane [keV]",
                      fontsize=10, color=TEXT_SECONDARY)
    ax_lin.set_xlim(edges[0], edges[-1])

    # Only the linear panel gets a subtitle: the log panel's top strip is taken by
    # the "born at <grid>" labels, and its y-axis already says the scale is log.
    ax_lin.set_title("linear count scale", fontsize=9, color=TEXT_SECONDARY,
                     loc="left", pad=4)

    plane = f" at z = {case['z_plane']:g} m" if case["z_plane"] is not None else ""
    fig.suptitle(f"Electron energy frequency distribution{plane}\n"
                 f"{case['tag']}  -  {energy_kev.size} electrons, "
                 f"{bin_kev:g} keV resolution",
                 fontsize=11, color=TEXT_PRIMARY, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)


def plot_comparison(path: Path, cases: list[dict], bin_kev: float) -> None:
    """Both cases on one axis, as counts and as fraction of their own electrons."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Same centred binning as the per-case figure, so the two can be read side by
    # side and the lines are not split across bin edges.
    top = max(c["energy_kev"].max() for c in cases)
    edges = (np.arange(int(np.round(top / bin_kev)) + 2, dtype=float) - 0.5) * bin_kev

    fig, (ax_abs, ax_rel) = plt.subplots(2, 1, figsize=(9.0, 7.0), sharex=True)
    fig.patch.set_facecolor("white")

    peaks = []
    for i, case in enumerate(cases):
        counts, _ = np.histogram(case["energy_kev"], bins=edges)
        colour = SERIES[i % len(SERIES)]
        label = case["tag"].replace("Updates_Trial_11_actual_Pimazzoni_", "").replace(
            "_final", "")
        ax_abs.stairs(counts, edges, color=colour, linewidth=1.6, label=label)
        ax_rel.stairs(100.0 * counts / counts.sum(), edges, color=colour,
                      linewidth=1.6, label=label)
        k = int(np.argmax(counts))
        peaks.append((label, k * bin_kev, int(counts[k])))

    # Direct labels, so identity is never colour-alone. They are placed after both
    # series are drawn: the peaks sit at the very top of the axis, where a naive
    # upward offset runs into the panel subtitle, so the text hangs below instead
    # and is staggered to keep the two labels apart.
    top = ax_abs.get_ylim()[1]
    for i, (label, energy, count) in enumerate(peaks):
        below = count > 0.75 * top
        ax_abs.annotate(f"{label}: peak {energy:.0f} keV",
                        xy=(energy, count),
                        xytext=(10, (-14 - 14 * i) if below else (6 + 14 * i)),
                        textcoords="offset points", fontsize=9, color=TEXT_PRIMARY,
                        va="top" if below else "bottom")

    for ax in (ax_abs, ax_rel):
        _style(ax)
    ax_abs.legend(frameon=False, fontsize=9, labelcolor=TEXT_SECONDARY, loc="upper right")

    ax_abs.set_ylabel(f"electrons per {bin_kev:g} keV", fontsize=10, color=TEXT_SECONDARY)
    ax_rel.set_ylabel("% of the case's own electrons", fontsize=10, color=TEXT_SECONDARY)
    ax_rel.set_xlabel("electron kinetic energy at the exit plane [keV]",
                      fontsize=10, color=TEXT_SECONDARY)
    ax_abs.set_xlim(edges[0], edges[-1])
    ax_abs.set_title("absolute counts - the 5x3 case emits more electrons in total",
                     fontsize=9, color=TEXT_SECONDARY, loc="left", pad=4)
    ax_rel.set_title("normalised - compares the shape of the two spectra",
                     fontsize=9, color=TEXT_SECONDARY, loc="left", pad=4)

    plane = cases[0]["z_plane"]
    suffix = f" at z = {plane:g} m" if plane is not None else ""
    fig.suptitle(f"Electron energy frequency distribution{suffix}: 5x1 vs 5x3",
                 fontsize=11, color=TEXT_PRIMARY, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("case_dir", type=Path, nargs="+",
                        help="finished case output directory")
    parser.add_argument("--bin-kev", type=float, default=1.0,
                        help="energy resolution of the frequency table (default 1 keV)")
    parser.add_argument("--outdir", type=Path, default=Path("."),
                        help="where the .txt and .png go (default: working directory)")
    parser.add_argument("--compare", action="store_true",
                        help="also write one figure overlaying every case given")
    args = parser.parse_args(argv)

    loaded = []
    for case_dir in args.case_dir:
        case = load_case(case_dir)
        spec = spectrum(case["energy_kev"], case["index"], len(case["centres"]),
                        args.bin_kev)

        txt_path = args.outdir / f"{case['tag']}_electron_energy_frequency.txt"
        png_path = args.outdir / f"{case['tag']}_electron_energy_frequency.png"
        write_table(txt_path, case, spec, args.bin_kev)
        plot_case(png_path, case, spec, args.bin_kev)
        print(f"{case['tag']}: {case['energy_kev'].size} electrons, "
              f"{spec['count'].size} occupied bins -> {txt_path.name}, {png_path.name}")
        loaded.append(case)

    if args.compare and len(loaded) > 1:
        path = args.outdir / "electron_energy_frequency_comparison.png"
        plot_comparison(path, loaded, args.bin_kev)
        print(f"comparison -> {path.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
