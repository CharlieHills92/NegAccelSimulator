#!/usr/bin/env python3
"""Build a background-gas density profile for an accelerator geometry.

SHAPE
-----
The profile falls from the source density at the upstream face of the plasma grid to
the tank density at the exit face of the grounded grid, and is HELD CONSTANT across the
axial thickness of every grid. The whole of the decrease is therefore carried by the
gaps, apportioned in proportion to gap length, so that:

  * the value at the PG upstream face is exactly the source density;
  * the value at the GG exit face is exactly the tank density;
  * each grid is a flat step, with no gradient inside its thickness;
  * every gap is a straight line between the two steps that bound it.

Putting the drop in the gaps rather than sampling one straight line across the whole
span is what makes the two endpoints come out exact. Flattening a single straight line
over the grids instead would leave the exit well above the tank value -- for the SPIDER
geometry the grounded grid is 12.5 mm of a 73.5 mm span, so the exit would land about
85 % high -- which matters because the exit density sets the stripping rate in the last
gap, where the beam is at full energy.

It is an idealisation. A molecular-flow calculation gives a steeper fall just downstream
of the PG and a flatter tail (see e.g. the AVOCADO profile in Agostinetti et al. 2016,
Fig. 7b). Use this to get a case running and to make the geometry dependence explicit,
not to quote a stripping loss.

DENSITIES
---------
Converted from the pressures the design papers quote, via n = P / (k_B T):

  SPIDER   source 0.3 Pa, tank 0.05 Pa, T = 300 K   (Agostinetti et al. 2011, Sec. 3:
           "the source and tank pressure (fixed at, respectively, 0.3 and 0.05 Pa)",
           with 300 K "assumed all along the accelerator in the STRIP code")
  MITICA   source 0.3 Pa, tank 0.02 Pa, T = 300 K   (Agostinetti et al. 2016, Sec. 4:
           "a uniform tank pressure of 0.02 Pa was assumed downstream of the GG", and a
           mass flow "that determines 0.3 Pa at room temperature")

OUTPUT
------
Two whitespace-separated columns, z in metres and gas number density in m^-3, with no
header or comment lines -- that is all load_density_profile() in funct.cpp will parse.
The profile is extended flat to both ends of the simulation domain so that a particle
never falls outside the interpolation range.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

K_B = 1.380649e-23  # J/K, exact (SI 2019)


def number_density(pressure_pa: float, temperature_k: float) -> float:
    """Ideal-gas number density in m^-3."""
    return pressure_pa / (K_B * temperature_k)


def grid_spans(geometry: dict) -> list[tuple[float, float, str]]:
    """Axial extent of every solid, sorted upstream to downstream."""
    spans = []
    for solid in geometry["solids"]:
        z = solid["zProfileMeters"]
        spans.append((min(z), max(z), solid.get("name", "?")))
    spans.sort(key=lambda s: s[0])
    return spans


def build_profile(spans, n_source: float, n_tank: float,
                  z_domain_min: float, z_domain_max: float):
    """Flat across each grid, linear across each gap, exact at both ends."""
    if len(spans) < 2:
        raise SystemExit("need at least two grids to build a profile")

    gaps = [spans[i + 1][0] - spans[i][1] for i in range(len(spans) - 1)]
    total_gap = sum(gaps)
    if total_gap <= 0.0:
        raise SystemExit("grids leave no gap to distribute the density drop over")

    drop = n_source - n_tank
    points: list[tuple[float, float]] = []

    # Upstream of the PG the gas is at source density: flat lead-in.
    if z_domain_min < spans[0][0]:
        points.append((z_domain_min, n_source))

    n = n_source
    for index, (z0, z1, _name) in enumerate(spans):
        points.append((z0, n))        # grid entry
        points.append((z1, n))        # grid exit, same value -> flat step
        if index < len(gaps):
            n -= drop * gaps[index] / total_gap

    # Downstream of the GG the gas is at tank density: flat tail.
    if z_domain_max > spans[-1][1]:
        points.append((z_domain_max, n_tank))

    return points


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("geometry", type=Path, help="geometry JSON to take the grid spans from")
    ap.add_argument("--out", type=Path, required=True, help="profile file to write")
    ap.add_argument("--source-pressure", type=float, required=True, help="Pa, in the ion source")
    ap.add_argument("--tank-pressure", type=float, required=True, help="Pa, downstream of the GG")
    ap.add_argument("--temperature", type=float, default=300.0, help="K (default 300)")
    args = ap.parse_args(argv)

    geometry = json.loads(args.geometry.read_text())
    domain = geometry["domain"]
    z_min = float(domain["zStartMeters"])
    z_max = z_min + float(domain["zSizeMeters"])

    n_source = number_density(args.source_pressure, args.temperature)
    n_tank = number_density(args.tank_pressure, args.temperature)

    spans = grid_spans(geometry)
    points = build_profile(spans, n_source, n_tank, z_min, z_max)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as handle:
        for z, n in points:
            handle.write("%.6f\t%.5E\n" % (z, n))

    print("%s: %d points, %.3E -> %.3E m^-3 over z = %.4f .. %.4f m"
          % (args.out, len(points), n_source, n_tank, z_min, z_max))
    for z0, z1, name in spans:
        print("   %-4s flat over %.4f .. %.4f m" % (name, z0, z1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
