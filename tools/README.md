# Python workflow

`tools/negaccel_workflow.py` owns case authoring and scan orchestration while the C++ simulator owns execution of one resolved case JSON.

## Preferred authoring flow

Edit the organized Python-side authoring file first, then materialize the canonical runtime JSON from it:

```bash
python3 tools/negaccel_workflow.py author-case negaccel-authoring.example.json
```

This writes `MITICA_1ap_authoring_example/MITICA_1ap_authoring_example.json` by default. The authoring model is grouped by geometry, boundary conditions, particle source, magnetic field, gas interactions, surface interactions, run controls, and outputs.

Geometry authoring is now file-backed. The authoring JSON stores `geometry.path`, which points to an external geometry JSON file. Relative paths resolve from the authoring JSON location, and example geometry JSON files live under `tools/Templates/*.json`.

An authoring geometry block now looks like this:

```json
"geometry": {
  "path": "tools/Templates/MITICA_1ap.json"
}
```

In the GUI, open an existing geometry JSON, edit the geometry name and solids, then save that geometry to the path you want referenced from the authoring file. `tools/Templates/` is only the default folder of example geometry files.

You can override authoring values directly from the CLI too:

```bash
python3 tools/negaccel_workflow.py author-case negaccel-authoring.example.json \
  --case-tag MITICA_1ap_fast_test \
  --set run.particleCount=25000 \
  --set boundaryConditions.gridVoltagesVolts.extractionGrid=7000
```

Authoring boundary values can also be expressions. For `boundaryConditions.boundaries[*].value`, arithmetic like `5 * 700` is accepted, and names like `EG` or `AG1` resolve from the other boundary `name` fields in the same authoring document. When using `--set` from the shell, quote values containing spaces or `*`, for example:

```bash
python3 tools/negaccel_workflow.py author-case negaccel-authoring.example.json \
  --set 'boundaryConditions.boundaries[8].value=5 * EG'
```

## Edit and run one case

If you want to inspect or hand-edit the resolved runtime contract directly, start from the runtime example case, change the fields you care about, then run the simulator on that JSON:

```bash
cp negaccel-config.example.json my_case.json
```

Typical edits in `my_case.json` are:

- `simulation.particleCount` to change the Monte Carlo particle count
- `boundaryConditions.boundaries[*].value` to change grid or domain boundary voltages
- `geometry.domain.zStartMeters` to move the domain origin explicitly instead of relying on accelerator-specific defaults
- `externalMagneticField.directory` or `externalMagneticField.file` to choose the magnetic-field source explicitly
- `physics.stripping.minimumZMeters` to move the secondary-generation start plane
- `physics.surfaceCollisions.minimumImpactZMeters` to move the surface-collision generation cutoff
- `gasDensity.profiles[*].source.path` to point to a different tabulated density file

Then build and run:

```bash
source ./setup_environment.sh
make -j4 NegAccelExec
./NegAccelExec my_case.json
```

`NegAccelExec` accepts either a full JSON path or a case stem. It writes outputs next to the case JSON.

## Build one case

This command works on the canonical runtime JSON template directly:

```bash
python3 tools/negaccel_workflow.py build-case \
  negaccel-config.example.json \
  --case-tag my_custom_case \
  --set simulation.particleCount=25000 \
  --set boundaryConditions.electrodes[0].voltageVolts=7000
```

By default this writes `my_custom_case/my_custom_case.json`.

## Expand a scan

```bash
python3 tools/negaccel_workflow.py expand-scan negaccel-scan.example.json
```

This creates one folder per generated case and writes a `scan-manifest.json` under the configured scan output directory.

The scan template can point either to the canonical runtime JSON or to the higher-level authoring JSON. `negaccel-scan.example.json` now demonstrates the preferred authoring-first flow, so scan overrides and `scan.parameterPath` are applied to the organized authoring fields before each case is materialized into the runtime contract.

## Run a scan

```bash
python3 tools/negaccel_workflow.py run-scan \
  negaccel-scan.example.json \
  --simulator ./NegAccelExec
```

The Python tool expands the scan first, then runs the simulator once per generated case JSON.

## Building a filter field

`make_filter_field.py` turns a tabulated axial Bx(z) profile into a `.fld` the
simulator can load as a filter field. Run it with `--help`; its module docstring
carries the conventions it assumes and the accuracy it can claim.

It copies its mesh from an existing `.fld` rather than choosing one, because the
mesh is not a free choice: the loader derives a single cubic step for all three
axes, and refuses to add together fields whose meshes differ. A field on its own
mesh will not load beside the others.

It verifies its own output by re-reading the file it just wrote and exits
non-zero if the agreement with the input profile is worse than the requested
tolerance. That bounds the interpolation only -- when the profile was read off a
printed figure, the digitisation is the larger error by far.

## The exit-plane dump

A finished case writes every particle crossing the export plane to
`Summary/<case>final_map_outside.txt`: nine columns, `x y z vx vy vz I m q`.
Two things to know about it.

**The units are not what the old header said.** `m` is in u and `q` in e, not kg
and C — IBSimu's `DIAG_MASS` is `p.m()/MASS_U` and `DIAG_CHARGE` is
`p.q()/CHARGE_E`. An electron reads `5.486e-04` and `-1.0`. The header printed
`m[kg] q[C]` until Dec 2026.

**The current column is only usable in files written after Dec 2026.** It used
to go out as `%f`, six decimals, against a macroparticle current of order 1e-6 A:
every row of a 355 A/m² SPIDER run read exactly `-0.000006`, so the weights were
all identical and their sum came out 6% under the run's own summary. The writer
now uses nine-decimal scientific, which is ten significant digits on every column
whatever its magnitude.

Set `diagnostics.planes.emitterExportFormat` to `binary` or `both` to get a
`.npy` beside it:

```python
import numpy as np
a = np.load("Summary/<case>final_map_outside.npy")
a["I"].sum()        # exact float64, columns addressed by name
```

It is a structured float64 array, so it round-trips the simulator's values
exactly where the text form rounds to ten digits, and it is about 2.5x smaller.
`.npy` rather than HDF5 because the writer is sixty lines of `NpyWriter.h` with
no library behind it, while HDF5 would put a hard dependency into a build that
today needs only GSL, GTK and cairo; `.npy` rather than `.npz` because a zip
container earns its keep when there are several arrays to bundle and there is one
table here. The plane position, which the text header carries, is the `z` column.
Default stays `text`, so a case that says nothing writes what it always wrote.
