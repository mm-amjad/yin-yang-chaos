# Chaos in the double pendulum from repeated approaches to a saddle

Numerical code for studying transit between potential wells in a frictionless physical
double pendulum (two uniform rods), at energies between its two saddle equilibria.

At the working energy E = −4.9 J the lower rod can go over the top and the upper rod
cannot. A hyperbolic periodic orbit *h* crosses the lower saddle, and an elliptic periodic
orbit *e* sits in the well. The stable and unstable manifolds of *h* are tubes that separate
transit from non-transit motion. The code finds these orbits, grows the manifolds, records
where they cross the section spanned by *e*, and follows points on that section through the
transit map. The method adapts Koon, Lo, Marsden and Ross (2000) and Burri and MacKay (2025).

## Running

```
pip install -r requirements.txt
python brake_orbits.py
```

Each script opens its figures in a window. Settings are constants at the top of each file.

| Script | What it does | Time |
|---|---|---|
| `hills_regions.py` | Accessible regions at three energies | 1 s |
| `single_trajectory.py` | One trajectory: potential landscape, Poincaré section, time series, energy check | 10 s |
| `brake_orbits.py` | Finds brake orbits at a given energy and classifies them by Greene's residue | 10 s |
| `manifolds_of_h.py` | Stable and unstable manifolds of *h* and their section crossings | 15 s |
| `heteroclinic_crossings.py --section S` or `T` | Heteroclinic footprints between *h*₀ and its 2π translate *h*₁ | 40 s |
| `manifolds_3d.py` | *h* and its manifolds mapped from the energy surface to R³ | 10 s |
| `yin_yang_spirals.py --purple forward` or `backward` | Transit-map images of the line p₁ = 0: the yin-yang spirals | 1 min |
| `long_run_section.py --duration SECONDS` | Long-run section of one orbit started next to *h* | 8 s per 1000 s of motion |

Times are approximate, on one CPU core. The default `long_run_section.py` run is 100 000 s of
motion, so expect it to take over ten minutes.

Shared code is in `pendulum_helpers.py` (equations of motion, monodromy matrix, Greene's
residue, eigenvector transport) and `section_helpers.py` (the orbits *h* and *e*, the section,
manifold growth).

## Research scripts

[`research`](research) holds the scripts written after the report was submitted: how much of the
motion is chaotic, the periodic orbits behind the regular part, and checks of numbers in the
report. Its [guide](research/README.md) lists every script.

## Report

There are two versions:

- **Submitted:** [`report/submitted`](report/submitted) holds the final project report as it was
  submitted ([PDF](report/submitted/submitted_report.pdf)), with its LaTeX source and figures. It
  contains some errors, which the updated version corrects.
- **Updated, in progress:** [`report/updated`](report/updated) holds the corrected version
  ([PDF](report/updated/updated_report.pdf)), with its LaTeX source and figures.

The diagram of the S and T sections as hemispheres (`Big S T.jpg`) and the diagram of the four
transit maps (`Transit_Maps`) are redrawn from sketches by Robert S. MacKay.

## Conventions

- State vector: (θ₁, θ₂, p₁, p₂), with angles measured from the downward vertical and p the
  canonical momenta.
- The section Σ_E is the arc θ₂ = f(θ₁) traced by *e*. θ₂ − f(θ₁) increases on its S-sheet and
  decreases on its T-sheet. The sign of θ̇₂ alone differs from this on about 4% of each sheet.
- W^u and W^s are the unstable and stable manifolds, written W⁻ and W⁺ in the project report.
- Greene's residue is computed from the full 4×4 monodromy matrix as R = (4 − Tr M)/4.
- `long_run_section.py` plots the canonical section momentum p̃₁ = p₁ + f′(θ₁)p₂. The manifold
  and transit-map figures plot p₁, as in the report.
