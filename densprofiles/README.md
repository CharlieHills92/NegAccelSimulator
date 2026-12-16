# Background-gas density profiles

Two columns, whitespace separated: **z in metres**, **gas number density in m⁻³**.
No header and no comment lines — `load_density_profile()` in `funct.cpp` parses every
line as data and will complain on anything else. That is why the provenance lives here
rather than inside the files.

A case selects one of these through `physics.stripping.densityProfile`.

## Files

| File | Geometry | Source → tank |
|---|---|---|
| `SPIDER_1ap_dens.txt` | `tools/Templates/SPIDER_1ap.json` | 0.3 Pa → 0.05 Pa |
| `MITICA_1ap_dens.txt` | `tools/Templates/MITICA_1ap.json` | 0.3 Pa → 0.02 Pa |

Both are generated, not hand-written:

```bash
python3 tools/make_density_profile.py tools/Templates/SPIDER_1ap.json \
    --out densprofiles/SPIDER_1ap_dens.txt \
    --source-pressure 0.3 --tank-pressure 0.05 --temperature 300

python3 tools/make_density_profile.py tools/Templates/MITICA_1ap.json \
    --out densprofiles/MITICA_1ap_dens.txt \
    --source-pressure 0.3 --tank-pressure 0.02 --temperature 300
```

Regenerate them whenever the grid positions in the geometry change — the steps are keyed
to the grid spans, so a moved grid silently invalidates the profile otherwise.

## Shape

The density falls from the source value at the **upstream face of the plasma grid** to the
tank value at the **exit face of the grounded grid**, and is held constant across the axial
thickness of every grid. All of the decrease is carried by the gaps, apportioned in
proportion to gap length. Consequently:

- the PG upstream face sits exactly at the source density;
- the GG exit face sits exactly at the tank density;
- each grid is a flat step with no gradient inside its thickness;
- each gap is a straight line joining the two steps that bound it;
- the profile is extended flat to both ends of the simulation domain, so a particle never
  falls outside the interpolation range.

For MITICA the five acceleration gaps are all 88 mm, so each carries an identical drop of
1.334 × 10¹⁹ m⁻³ and the profile reads as a clean staircase. For SPIDER the two gaps are
6 mm and 35 mm, so the second carries about six times the drop of the first.

## Densities

Converted with n = P / (k_B T), k_B = 1.380649 × 10⁻²³ J/K, T = 300 K:

| | Pressure | Density |
|---|---|---|
| Source | 0.3 Pa | 7.243 × 10¹⁹ m⁻³ |
| SPIDER tank | 0.05 Pa | 1.207 × 10¹⁹ m⁻³ |
| MITICA tank | 0.02 Pa | 4.829 × 10¹⁸ m⁻³ |

Pressures are the values the design papers quote:

- **SPIDER** — P. Agostinetti *et al.*, *Nucl. Fusion* **51** (2011) 063004, Sec. 3: the
  source and tank pressure "fixed at, respectively, 0.3 and 0.05 Pa", with 300 K "assumed
  all along the accelerator in the STRIP code".
- **MITICA** — P. Agostinetti *et al.*, *Nucl. Fusion* **56** (2016) 016015, Sec. 4: "a
  uniform tank pressure of 0.02 Pa was assumed downstream of the GG", and a gas mass flow
  "that determines 0.3 Pa at room temperature".

## What these are not

They are idealisations, built to make a case runnable and to make the geometry dependence
explicit. A molecular-flow calculation gives a markedly different shape — a steep fall
immediately downstream of the PG and a long flat tail, rather than a staircase; compare
the AVOCADO profile in Agostinetti *et al.* 2016, Fig. 7(b), where most of the pressure
drop has already happened by AG1. Since roughly 65 % of MITICA's stripping losses occur
between the PG and AG1, a stripping fraction computed on these profiles should not be
quoted as a result.
