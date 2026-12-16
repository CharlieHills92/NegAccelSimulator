# NegAccelSimulator

A 3D simulator of negative-ion beam extraction and acceleration, built on
[IBSimu](https://ibsimu.sourceforge.net/). For each case it solves the
electrostatic field with space charge, tracks the beam through the
extractor/accelerator and models the processes that cost current and
deposit power on the grids:

- stripping and other collisions with the background gas, using tabulated
  cross sections (`Cross-sections/`) and an axial gas-density profile;
- secondary particles (electrons, ions, neutrals) created by gas collisions
  and by impacts on the grids, followed through several generations;
- an external magnetic field (filter or deflection field) loaded from field
  maps;
- diagnostics: beamlet divergence at several planes, current and
  power on each grid, and a dump of every particle crossing the exit plane.

A Python layer (`tools/`) lets you author cases, generate parameter scans,
run them and post-process the results. A PySide6 GUI is included.

## Repository layout

| Path | Contents |
|---|---|
| `*.cpp`, `*.h` | Simulator (`NegAccelExec`) |
| `geom/` | Axisymmetric aperture/grid geometry functions |
| `Cross-sections/` | Tabulated cross sections for H/D species in H₂ |
| `densprofiles/` | Background-gas density profiles for the reference geometries (see its README) |
| `patches/ibsimu/`, `bootstrap_ibsimu.sh` | Patches applied to a pinned upstream IBSimu commit |
| `negaccel-*.schema.json` | JSON schemas for runtime cases, authoring cases and scans |
| `negaccel-*.example.json` | Example case, authoring case and scan |
| `tools/` | Python workflow, GUI and analysis scripts (see [`tools/README.md`](tools/README.md)) |
| `tools/Templates/` | Example geometries |

## Reference geometries

The repository includes only geometries taken from the published literature:

- `tools/Templates/SPIDER_1ap.json`: one aperture of the SPIDER
  extractor/accelerator (PG, EG, GG). P. Agostinetti *et al.*, *Nucl. Fusion*
  **51** (2011) 063004, doi:10.1088/0029-5515/51/6/063004.
- `tools/Templates/MITICA_1ap.json`: one aperture of the MITICA accelerator
  (PG, EG, AG1–AG4, GG). P. Agostinetti *et al.*, *Nucl. Fusion* **56** (2016)
  016015, doi:10.1088/0029-5515/56/1/016015.

Magnetic-field maps are **not** distributed. Point
`externalMagneticField` in the case JSON to your own maps, or build a filter
field from an axial profile with `tools/make_filter_field.py`.

## Building

You need a C++11 compiler, GSL, GTK3, cairo, pkg-config and the autotools
(autoconf, automake, libtool) to build IBSimu, plus `git` to fetch it.

```bash
source ./setup_environment.sh   # loads modules (Lmod) and sets IBSIMU paths
make                            # fetches + patches + builds IBSimu, then NegAccelExec
```

On a first build, `make` clones IBSimu at the pinned commit into
`libibsimu_patched/`, applies `patches/ibsimu/*.patch` and compiles it.
`setup_environment.sh` assumes an Lmod/EasyBuild cluster. On other systems,
make GSL, GTK3 and cairo visible to `pkg-config` and export
`NEGACCEL_ENV_READY=1` before running `make`.

Other targets: `make test_species_isotope` (a quick check that species
handling is isotope-aware), `make clean`, `make distclean`.

## Running

```bash
./NegAccelExec my_case.json          # or just the case stem
```

The simulator reads one fully resolved case JSON
(`negaccel-config.schema.json`) and writes its outputs (`Summary/`, `Plots/`,
`Data/`, `VTK/`) next to it.

To prepare cases from the higher-level authoring format and run scans:

```bash
python3 tools/negaccel_workflow.py author-case negaccel-authoring.example.json
python3 tools/negaccel_workflow.py expand-scan negaccel-scan.example.json
python3 tools/negaccel_workflow.py run-scan negaccel-scan.example.json --simulator ./NegAccelExec
```

GUI (requires `tools/gui_requirements.txt`):

```bash
python3 tools/negaccel_gui.py
```

[`tools/README.md`](tools/README.md) describes the full workflow, the override
syntax and the format of the exit-plane dump.

## Tests

```bash
cd tools && python3 -m unittest discover -s negaccel_app -t . -p 'test_*.py'
make test_species_isotope
```

## License

GPL-3.0-only, see [`LICENSE`](LICENSE). IBSimu, fetched and patched at build
time, is © Taneli Kalvas and also distributed under the GPL.
`include/nlohmann/json.hpp` is © Niels Lohmann, MIT licence.
