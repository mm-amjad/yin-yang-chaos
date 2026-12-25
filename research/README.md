# Research scripts

Scripts written after the report was submitted. They measure how much of the motion is chaotic, look for the periodic orbits behind the regular part, and check numbers used in the report. The scripts that made the report's figures are in the main folder.

This is working code: names are short, and most programs print plain columns that a comment at the top or the code itself describes. Results and figures are not included, only the programs and the small input files they need.

## Setup

- Python 3 with numpy, scipy and matplotlib. `report_numbers` also needs sympy and numba.
- A C++20 compiler with OpenMP. `./build.sh` compiles everything in about a minute, and `./build.sh loop_orbit` compiles one folder.
- [CAPD](https://github.com/CAPDGroup/CAPD) for the programs in `horseshoe` and `never_flips` that use interval arithmetic. `build.sh` skips them if it is not installed.

Run each script from its own folder. Many read files that another program in the folder writes, so check the order below or the file names at the top of the script. Many starts mean long runs: begin with a small number.

## Notation

Both rods are uniform, the first has mass 1 kg and length 1 m, and g = 9.81 m/s². `m` and `l` (or `MR` and `LR`) are the mass and length of the second rod divided by those of the first. Equal rods means m = l = 1. Energies are in joules, and `s` is the energy as a fraction of the way from the lower to the upper saddle.

- ***h***: brake orbit over the lower saddle, with the second rod upside down. D is the disc in the section spanned by it.
- ***e***: brake orbit in the well
- ***r***: rotating orbit, in which the second rod keeps turning over
- ***c***: loop orbit in the well
- **Residue**: Greene's residue R = (4 − Tr M)/4. An orbit is stable for 0 < R < 1.
- **Sequence**, such as 1 5: how many times the orbit crosses the disc spanned by *e* on each return to D

## Folders

- [`common`](#common): shared headers
- [`chaos_measure`](#chaos_measure): how much of the motion is chaotic
- [`ratio_scan`](#ratio_scan): regular share for other rods
- [`loop_orbit`](#loop_orbit): the loop orbit
- [`crossing_test`](#crossing_test): does crossing the saddle mean chaos?
- [`equal_rods_scan`](#equal_rods_scan): equal rods over a range of energies
- [`r_stability`](#r_stability): when is the rotating orbit stable?
- [`return_map_cones`](#return_map_cones): hyperbolicity of the return map
- [`transit_pieces`](#transit_pieces): transit pieces
- [`multiple_returns`](#multiple_returns): several returns in a row
- [`symmetric_routes`](#symmetric_routes): why other routes have stable ranges
- [`small_disc`](#small_disc): close to the lower saddle
- [`horseshoe`](#horseshoe): horseshoe with interval arithmetic
- [`horseshoe/energy_range`](#horseshoeenergy_range): horseshoe over a range of energies
- [`never_flips`](#never_flips): motion that never flips
- [`orbit_figures`](#orbit_figures): orbits on the Hill region
- [`spring_pendulum`](#spring_pendulum): spring pendulum
- [`h_section`](#h_section): the section spanned by h
- [`blank_spike`](#blank_spike): the long-run section
- [`report_numbers`](#report_numbers): numbers in the report
- [`report_figures`](#report_figures): figures in the updated report
- [`independent_check`](#independent_check): separate check: periodic orbits
- [`independent_check/return_map`](#independent_checkreturn_map): separate check: return map

### `common`

Headers used by several folders. `build.sh` adds this folder to the include path.

| File | What it does |
|---|---|
| [`dop.h`](common/dop.h) | Coefficients of the DOP853 integrator |
| [`gen.h`](common/gen.h) | Equations of motion for any rod masses and lengths, and the integrator |
| [`sec.h`](common/sec.h) | Section θ₁ = 0, θ̇₁ > 0 in coordinates (θ₂, p₂): crossings, derivative, Newton search for periodic orbits |

### `chaos_measure`

How much of the motion is chaotic. Equal rods. Measures the regular share of the energy surface and tests how evenly single orbits fill the section spanned by *h*.

| File | What it does |
|---|---|
| [`core.py`](chaos_measure/core.py) | Equations of motion, brake orbits and residues for equal rods |
| [`flow.h`](chaos_measure/flow.h) | The same in C++, with crossings of the section spanned by *h* |
| [`setup.py`](chaos_measure/setup.py) | `setup.py E ...` writes `n_<E>.txt`: the curve of *h* and the volumes the C++ programs need |
| [`chaos.cpp`](chaos_measure/chaos.cpp) | Lyapunov exponents from uniform starts on the energy surface |
| [`lyap.cpp`](chaos_measure/lyap.cpp) | Lyapunov exponents from uniform starts on the section |
| [`acc.cpp`](chaos_measure/acc.cpp) | Mean return time, and the volume reached from the section |
| [`vol.cpp`](chaos_measure/vol.cpp) | Share of starts that have not crossed the saddle after a given time |
| [`wind.cpp`](chaos_measure/wind.cpp) | Counts half turns made next to *h* before leaving it |
| [`erg.cpp`](chaos_measure/erg.cpp) | Follows one long orbit on the section |
| [`erg2.py`](chaos_measure/erg2.py) | Tests whether that orbit covers the section evenly |
| [`rot.py`](chaos_measure/rot.py) | Finds symmetric rotating periodic orbits and their residues |
| [`summary.py`](chaos_measure/summary.py) | Summarises the output of `chaos` by energy |
| [`figure.py`](chaos_measure/figure.py) | Plots the regular share against energy |

```
mkdir out
python setup.py -3.5
./chaos n_-3.5.txt 1000 1000 1 > out/c_-3.5_s1.txt     # file, starts, time, seed
python summary.py
```

### `ratio_scan`

Regular share for other rods. Second rod with mass m and length l (first rod 1 kg, 1 m). The energy is given by s, its fraction of the way from the lower to the upper saddle.

| File | What it does |
|---|---|
| [`scan.cpp`](ratio_scan/scan.cpp) | Regular share from uniform starts, `scan m l s N T seed` |
| [`mapc.cpp`](ratio_scan/mapc.cpp) | Residues of the brake orbit *e* and the rotating orbit *r* over a grid of m and s |
| [`gcore.py`](ratio_scan/gcore.py) | Residues of *e* and *r* in Python. Does not check that *e* closes, so prefer `mapc` |
| [`m3_l1.25/core.py`](ratio_scan/m3_l1.25/core.py) | Equations for m = 3, l = 1.25 |
| [`m3_l1.25/flow.h`](ratio_scan/m3_l1.25/flow.h) | The same in C++ |
| [`m3_l1.25/setup.py`](ratio_scan/m3_l1.25/setup.py) | Curve of *h*, as in `chaos_measure` |
| [`m3_l1.25/erg.cpp`](ratio_scan/m3_l1.25/erg.cpp) | Follows one long orbit on the section |
| [`m3_l1.25/erg2.py`](ratio_scan/m3_l1.25/erg2.py) | Tests whether it covers the section evenly |
| `seed` | Input data |

### `loop_orbit`

The loop orbit. The periodic orbit *c* that stays in the well and sits at the centre of the two thin islands.

| File | What it does |
|---|---|
| [`cmap.cpp`](loop_orbit/cmap.cpp) | Continues a periodic orbit over a grid of m and s |
| [`cpt.cpp`](loop_orbit/cpt.cpp) | Continues the loop orbit from equal rods to one choice of m, l and s |
| [`one.cpp`](loop_orbit/one.cpp) | Newton search for one periodic orbit from a given guess |
| [`isl.cpp`](loop_orbit/isl.cpp) | Finds regular orbits in the well and the periodic orbit at the centre of each island |
| [`isl2.cpp`](loop_orbit/isl2.cpp) | The same, stopping early on chaotic orbits and also listing regular orbits that rotate |
| [`pre.py`](loop_orbit/pre.py) | Draws random rods and energies and sorts them by which of the orbits *e*, *r* and *c* are stable |
| [`mapfig.py`](loop_orbit/mapfig.py) | Plots the stability map |
| `jobs.txt` | Input data |

Build `ratio_scan` first: `pre.py` uses its `mapc`.

### `crossing_test`

Does crossing the saddle mean chaos? 100 combinations of rods and energy (listed in `cases`), 1,000 starts each. For every start: is it regular or chaotic, and does it cross the saddle?

| File | What it does |
|---|---|
| [`split.cpp`](crossing_test/split.cpp) | The test, `split m l s N T tol seed` |
| [`go.sh`](crossing_test/go.sh) | First run of one case |
| [`conf.sh`](crossing_test/conf.sh) | Repeats apparent exceptions for 10,000 s at tolerance 1e-12 |
| [`rob.py`](crossing_test/rob.py) | Draws 12 cases to repeat with other settings |
| [`rob.sh`](crossing_test/rob.sh) | Runs one of them |
| [`rres.cpp`](crossing_test/rres.cpp) | Residue and period of the rotating orbit *r* |
| [`an.py`](crossing_test/an.py) | Quick summary of the first runs |
| [`an2.py`](crossing_test/an2.py) | Combines runs and repeats into `table.csv` |
| `cases`, `jobsr`, `r_res.txt` | Input data |

```
mkdir run conf rob
xargs -P 4 -L 1 bash go.sh < cases
while read m l s; do bash conf.sh $m $l $s A; bash conf.sh $m $l $s B; done < cases
python an2.py
```

### `equal_rods_scan`

Equal rods over a range of energies. The crossing test for equal rods at the 26 energies in `es`, next to the residue of the rotating orbit *r*.

| File | What it does |
|---|---|
| [`run_one.sh`](equal_rods_scan/run_one.sh) | One energy: 1,000 starts, then repeats regular orbits that cross for 10,000 s at tolerance 1e-12 |
| [`an.py`](equal_rods_scan/an.py) | Summary of the first runs |
| [`resr.py`](equal_rods_scan/resr.py) | Residue of *r* against energy |
| [`low.py`](equal_rods_scan/low.py) | The same near the lower saddle |
| [`figure.py`](equal_rods_scan/figure.py) | Plots both. The counts from 4,000 extra starts at −3.1 and −3 J are typed in |
| `es`, `resr.txt` | Input data |

```
mkdir run conf                          # build crossing_test first
while read E; do bash run_one.sh $E; done < es
python an.py
python figure.py resr.txt
```

### `r_stability`

When is the rotating orbit stable? Calculates the stability of the rotating orbit *r* from averages over one turn of the lower rod, without fitted numbers.

| File | What it does |
|---|---|
| [`av.py`](r_stability/av.py) | Averaging at leading order |
| [`av2.py`](r_stability/av2.py) | The same in coordinates that are exact without gravity |
| [`hill.py`](r_stability/hill.py) | The orbit by repeated quadratures, and its stability from a Hill equation |
| [`bnd0.py`](r_stability/bnd0.py) | Residue of *r* from `hill.py` |
| [`bnd.py`](r_stability/bnd.py) | Compares it with the integrated residues in `../crossing_test/r_res.txt` |
| [`lc.py`](r_stability/lc.py) | Length ratio below which *r* is stable at the upper saddle |
| [`pre.py`](r_stability/pre.py) | Picks new cases on either side of the stability boundary |
| [`gaps.cpp`](r_stability/gaps.cpp) | Times between saddle crossings for chosen starts |
| [`figr.py`](r_stability/figr.py) | Plots the boundary (needs `../crossing_test/table.csv`) |
| `newcases` | Input data |

### `return_map_cones`

Hyperbolicity of the return map. Return map of the section disc D spanned by *h*. Tests where a cone condition fails after k returns; the set where it fails is called B_k. Here m = 3 and l = 1.25; `equal_rods/flow.h` is the version for equal rods.

| File | What it does |
|---|---|
| [`core.py`](return_map_cones/core.py) | Equations of motion and brake orbits |
| [`flow.h`](return_map_cones/flow.h) | The same in C++ |
| [`equal_rods/flow.h`](return_map_cones/equal_rods/flow.h) | `flow.h` for equal rods |
| [`setup.py`](return_map_cones/setup.py) | Curve of *h* |
| [`hypk.cpp`](return_map_cones/hypk.cpp) | Stretching factors and angles over blocks of k returns |
| [`an.py`](return_map_cones/an.py) | Share of D where the cone condition fails |
| [`esc.cpp`](return_map_cones/esc.cpp) | Follows orbits until they enter B_k |
| [`escan.py`](return_map_cones/escan.py) | Escape rate and exponent from that |
| `n_0.txt`, `n_6.38.txt`, `equal_rods/n_-3.5.txt` | Input data |

### `transit_pieces`

Transit pieces. Splits the return map of D by how many times the orbit crosses the disc spanned by *e* on the way.

| File | What it does |
|---|---|
| [`core.py`](transit_pieces/core.py) | Equations of motion for the rods given by `MR` and `LR` |
| [`flow.h`](transit_pieces/flow.h) | The same in C++ |
| [`setup.py`](transit_pieces/setup.py) | `setup.py s file`: curve of *h* |
| [`ecurve.py`](transit_pieces/ecurve.py) | `ecurve.py s file`: curve of *e* |
| [`hypk.cpp`](transit_pieces/hypk.cpp) | Stretching and angles over k returns |
| [`facl.h`](transit_pieces/facl.h) | Return map with crossings of *e*, shared by the programs here |
| [`fac.cpp`](transit_pieces/fac.cpp) | Crossings, times and stretching in each piece of a return |
| [`fa.py`](transit_pieces/fa.py) | Summary of `fac` |
| [`part.cpp`](transit_pieces/part.cpp) | Crossing numbers of the first returns on a grid of D |
| [`partl.h`](transit_pieces/partl.h) | Shared part of `part` and `dirl` |
| [`pa.py`](transit_pieces/pa.py) | Largest connected pieces with the same crossing numbers |
| [`dirl.cpp`](transit_pieces/dirl.cpp) | Share of D whose first k returns are all direct |
| [`d1.sh`](transit_pieces/d1.sh) | Runs `dirl` at one energy |
| [`figd.py`](transit_pieces/figd.py) | Plots the direct returns |

```
export MR=1 LR=1                       # mass and length of the second rod over the first
python setup.py 0.25025484 h.txt       # -4.9 J for equal rods
python ecurve.py 0.25025484 e.txt
./fac h.txt e.txt 6000 1 > f49.txt
python fa.py f49.txt
```

### `multiple_returns`

Several returns in a row. Labels each return to D by the number of times it crosses the disc of *e*, and finds the periodic orbits with a given sequence of labels.

| File | What it does |
|---|---|
| [`core.py`](multiple_returns/core.py) | Equations of motion for the rods given by `MR` and `LR` |
| [`flow.h`](multiple_returns/flow.h) | The same in C++ |
| [`setup.py`](multiple_returns/setup.py) | Curve of *h* |
| [`ecurve.py`](multiple_returns/ecurve.py) | Curve of *e* |
| [`hypk.cpp`](multiple_returns/hypk.cpp) | Stretching and angles over k returns |
| [`facl.h`](multiple_returns/facl.h) | Return map with crossings of *e* |
| [`poh.h`](multiple_returns/poh.h) | Newton search for orbits that close after k returns |
| [`follow.cpp`](multiple_returns/follow.cpp) | Follows every sequence that a large enough share of starts have |
| [`itin.cpp`](multiple_returns/itin.cpp) | Sequences on a grid of D |
| [`codes.py`](multiple_returns/codes.py) | Counts the sequences |
| [`bk.cpp`](multiple_returns/bk.cpp) | The sets B_k |
| [`po.cpp`](multiple_returns/po.cpp) | Periodic orbit from a given guess |
| [`scan.cpp`](multiple_returns/scan.cpp) | Periodic orbits from random guesses |
| [`scanb.cpp`](multiple_returns/scanb.cpp) | Periodic orbits from guesses in B_k |
| [`hs.py`](multiple_returns/hs.py) | Follows a periodic orbit in energy |
| [`br.py`](multiple_returns/br.py) | Prints one branch of periodic orbits |
| [`br3.py`](multiple_returns/br3.py) | The third orbit with sequence 1 5 |
| [`rb.py`](multiple_returns/rb.py) | The rotating orbit |
| [`win.py`](multiple_returns/win.py) | Ends of the energy ranges where an orbit is stable |
| [`isl.cpp`](multiple_returns/isl.cpp) | Size of the island round a periodic orbit |
| [`ist.py`](multiple_returns/ist.py) | Island size along a branch |
| [`figm.py`](multiple_returns/figm.py) | Summary figure |
| `br_a.txt`, `br_b.txt`, `br_r.txt`, `br_t.txt` | Input data |

Set `MR` and `LR` as in `transit_pieces`. `br.py`, `br3.py`, `rb.py`, `win.py` and `ist.py` interpolate the curve of *h* between files made first with

```
for s in $(seq 0.18 0.02 0.44); do python setup.py $s h_$s.txt; done
```

The `br_*.txt` files are branches of periodic orbits: s, θ₁, p̃₁, residue, period, energy.

### `symmetric_routes`

Why other routes have stable ranges. Finds the periodic orbits that cross the saddle and are symmetric under time reversal, and splits each into two halves to see when it is stable.

| File | What it does |
|---|---|
| [`sym.cpp`](symmetric_routes/sym.cpp) | Finds the orbits by shooting between symmetry lines |
| [`ent.cpp`](symmetric_routes/ent.cpp) | The same, with the matrix of half the orbit |
| [`load.py`](symmetric_routes/load.py) | Reads the output of `ent` from `e/` |
| [`st2.py`](symmetric_routes/st2.py) | Statistics of stable orbits |
| [`br15.py`](symmetric_routes/br15.py) | The orbits with sequence 1 5 |
| [`win2.py`](symmetric_routes/win2.py) | Energies with a stable crossing orbit |
| [`fig15.py`](symmetric_routes/fig15.py) | Figure |
| [`check_scipy.py`](symmetric_routes/check_scipy.py) | Separate check of one orbit with scipy |
| `ej` | Input data |

`ej` lists the m, l and s to run `ent` on, with one output file per line in `e/`.

### `small_disc`

Close to the lower saddle. Share of D where the cone condition fails, against rods and energy.

| File | What it does |
|---|---|
| [`core.py`](small_disc/core.py) | Equations of motion |
| [`flow.h`](small_disc/flow.h) | The same in C++ |
| [`setup.py`](small_disc/setup.py) | Curve of *h* |
| [`hypk.cpp`](small_disc/hypk.cpp) | Stretching and angles over k returns |
| [`hypt.cpp`](small_disc/hypt.cpp) | The same for one return, with return times |
| [`one.sh`](small_disc/one.sh) | One case with `hypk` |
| [`t.sh`](small_disc/t.sh) | One case with `hypt` |
| [`at.py`](small_disc/at.py) | Summary of the `hypt` runs |

### `horseshoe`

Horseshoe with interval arithmetic. Checks with interval arithmetic that the return map to θ₁ = 0, θ̇₁ > 0 has a topological horseshoe at −4.9 J, for equal rods. A horseshoe can have measure zero. Needs [CAPD](https://github.com/CAPDGroup/CAPD) (commit 99f53fd7a6fb9087c9f83f7e1ce15c2fbcc138bb).

| File | What it does |
|---|---|
| [`horseshoe.cpp`](horseshoe/horseshoe.cpp) | The check |
| [`chain.cpp`](horseshoe/chain.cpp) | Finds a homoclinic orbit in ordinary arithmetic |
| [`mk.cpp`](horseshoe/mk.cpp) | Builds the boxes in `ch6.txt` from it |
| `ch6.txt` | Input data |

`./horseshoe ch6.txt 1 1 1 1 -49 10 1.6e-7 1.6e-7 3e-8 3e-8 10` takes about 40 s.

### `horseshoe/energy_range`

Horseshoe over a range of energies. The same check for whole intervals of energy at once. Energies are integers in micro-joules.

| File | What it does |
|---|---|
| [`horseshoe_range.cpp`](horseshoe/energy_range/horseshoe_range.cpp) | The check for one file of boxes |
| [`check_cover.py`](horseshoe/energy_range/check_cover.py) | Tests that the intervals leave no gap |
| [`cont.cpp`](horseshoe/energy_range/cont.cpp) | Continues the homoclinic orbit in energy |
| [`sec.h`](horseshoe/energy_range/sec.h) | Section and half return map used by `cont` |
| [`tune.py`](horseshoe/energy_range/tune.py) | Chooses box sizes |
| [`drive.py`](horseshoe/energy_range/drive.py) | Runs the check over a range of energies and writes the boxes to `cert/` |
| [`drive2.py`](horseshoe/energy_range/drive2.py) | The same, in order of energy |
| [`samp.py`](horseshoe/energy_range/samp.py) | Tests random points of the boxes with scipy |
| `tune.txt`, `dn.txt`, `up.txt` | Input data |

The files `drive.py` writes to `cert/` are not included (39 MB). To make and check them:

```
mkdir cert
python drive.py -5000000 -4800000 40000     # first and last energy, block size
for f in cert/*.txt; do ./horseshoe_range $f 1 1 1 1 > ${f%.txt}.check; done
python check_cover.py cert
```

### `never_flips`

Motion that never flips. Bounds the share of motion in which the second rod never turns over.

| File | What it does |
|---|---|
| [`cap.cpp`](never_flips/cap.cpp) | Upper bound with interval arithmetic (needs CAPD, see `horseshoe`) |
| [`est.cpp`](never_flips/est.cpp) | Estimate from random starts |

### `orbit_figures`

Orbits on the Hill region. Figures of orbits in configuration space, equal rods.

| File | What it does |
|---|---|
| [`hill_orbits.py`](orbit_figures/hill_orbits.py) | *h*, *e* and the rotating orbit *r* at −4.9 J |
| [`hill_trips.py`](orbit_figures/hill_trips.py) | Single trips over the saddle, and the stable orbits with sequence 1 5 |
| [`find.py`](orbit_figures/find.py) | Finds those orbits |
| [`torus.py`](orbit_figures/torus.py) | Tests that orbits near a stable one keep its sequence |

```
python hill_orbits.py
```

### `spring_pendulum`

Spring pendulum. The same questions about islands for the spring pendulum with spring constant k.

| File | What it does |
|---|---|
| [`spr.h`](spring_pendulum/spr.h) | Equations of motion |
| [`spr.cpp`](spring_pendulum/spr.cpp) | Islands from random starts |
| [`spscan.cpp`](spring_pendulum/spscan.cpp) | Symmetric periodic orbits over a range of energies |
| [`spsym.cpp`](spring_pendulum/spsym.cpp) | The same, only the stable ones, with the size of their islands |
| [`pairs.py`](spring_pendulum/pairs.py) | Pairs neighbouring energies where an orbit becomes stable |
| [`spref.cpp`](spring_pendulum/spref.cpp) | Refines those pairs and measures the islands |
| [`sp.py`](spring_pendulum/sp.py) | Island sizes against return time |
| [`sy.py`](spring_pendulum/sy.py) | The same for the symmetric orbits |

### `h_section`

The section spanned by h. Works through the double pendulum versions of the calculations in Burri and MacKay, *Motion in Aubry's galaxy* (2025), on the section spanned by *h*, and compares it with the section spanned by *e*.

| File | What it does |
|---|---|
| [`dpc.py`](h_section/dpc.py) | Finds *h* and *e* and writes a `.tab` file for each case |
| [`dp2.h`](h_section/dp2.h) | Equations of motion and both sections |
| [`dp2.cpp`](h_section/dp2.cpp) | Main program: orbits, return times, Lyapunov exponents, manifold and transit regions |
| [`run_all.sh`](h_section/run_all.sh) | Runs the main cases into `d/` |
| [`long.cpp`](h_section/long.cpp) | Follows one start for longer |
| [`long2.cpp`](h_section/long2.cpp) | The same, recording when it first crosses the saddle |
| [`sty.py`](h_section/sty.py) | Shared plot style |
| [`adia.py`](h_section/adia.py) | Adiabatic invariant for a light second rod |
| [`fig1_hill.py`](h_section/fig1_hill.py) | Figure 1 |
| [`fig2_sections.py`](h_section/fig2_sections.py) | Figure 2 |
| [`fig3_lyapunov.py`](h_section/fig3_lyapunov.py) | Figure 3 |
| [`fig4_integrable_limit.py`](h_section/fig4_integrable_limit.py) | Figure 4 |
| [`fig5_manifold.py`](h_section/fig5_manifold.py) | Figure 5 |
| [`fig6_return_time.py`](h_section/fig6_return_time.py) | Figure 6 |
| [`fig7_transit.py`](h_section/fig7_transit.py) | Figure 7 |
| [`fig8_adiabatic.py`](h_section/fig8_adiabatic.py) | Figure 8 |
| [`fig9_overlap.py`](h_section/fig9_overlap.py) | Figure 9 |
| [`an.py`](h_section/an.py) | Volume reached from the section |
| [`fa.py`](h_section/fa.py) | Counts regular starts |
| [`unif.py`](h_section/unif.py) | Tests whether one orbit covers the section evenly |
| [`stuck.py`](h_section/stuck.py) | Follows starts with low exponents |
| [`ov.py`](h_section/ov.py) | Energy where the entry and exit regions first overlap |
| [`ov2.py`](h_section/ov2.py) | The same on a finer grid |
| `g40.tab`, `g400.tab` | Input data |

Cases: `eq49`, `eq35`, `eq1` are equal rods at −4.9, −3.5 and 1 J; `hv` is m = 3, l = 1.25 at 6.38 J; `m0.03`, `m0.1`, `m0.3` are light second rods.

```
mkdir d
python dpc.py
bash run_all.sh
./dp2 eq49.tab mftle 8000 1 1000 > d/mf_eq49      # Lyapunov exponents on the section spanned by e
./dp2 eq49.tab orb .1 .2 1000000 > d/orb_eq49     # one long orbit (also needed for eq35, eq1, hv)
./dp2 eq49.tab rand 3000000 7 2000 > d/rand_eq49  # return times
./dp2 eq49.tab grid 1000 1000 500 > d/grid_eq49
./dp2 eq49.tab growth .1 .2 3000 1 > d/gr_eq49
python fig1_hill.py
```

### `blank_spike`

The long-run section. The long run in `long_run_section.py` with crossings selected both ways: by the sign of θ̇₂, which leaves the lower spike blank, and by the direction through the section.

| File | What it does |
|---|---|
| [`setup_e.py`](blank_spike/setup_e.py) | Writes the curve of *e* to `e_section.txt` |
| [`common.h`](blank_spike/common.h) | Section and sheets |
| [`flow_e.h`](blank_spike/flow_e.h) | Equations of motion |
| [`longrun.cpp`](blank_spike/longrun.cpp) | The long orbit, every crossing |
| [`launch.cpp`](blank_spike/launch.cpp) | Lyapunov exponents for given starts |
| [`crossings.cpp`](blank_spike/crossings.cpp) | Next crossings of given starts |
| [`section.py`](blank_spike/section.py) | Geometry of the section |
| [`figure.py`](blank_spike/figure.py) | Figure |
| `start_offset.txt` | Input data |

```
python setup_e.py
./longrun 100000 $(cat start_offset.txt) | gzip > long_orbit_100000s.txt.gz
```

### `report_numbers`

Numbers in the report. Recalculates numbers in the report with separate equations of motion (sympy and scipy, with numba for the long runs), at −4.9 J unless stated.

| File | What it does |
|---|---|
| [`dp.py`](report_numbers/dp.py) | Equations of motion, brake orbits and residues |
| [`fast.py`](report_numbers/fast.py) | Compiled version, with the section spanned by *e* and the manifold footprint |
| [`brake_orbits_table.py`](report_numbers/brake_orbits_table.py) | Table of *h* and *e*, and how they change with energy |
| [`manifold_discs.py`](report_numbers/manifold_discs.py) | Areas of the manifold discs and where their edges cross (writes `W.npy`) |
| [`winding_rate.py`](report_numbers/winding_rate.py) | Winding of the transit image (needs `W.npy`) |
| [`transit_returns.py`](report_numbers/transit_returns.py) | Volume reached, and repeated transits (needs `W.npy`) |
| [`lyapunov_on_section.py`](report_numbers/lyapunov_on_section.py) | Lyapunov exponents on the section |
| [`regular_volume.py`](report_numbers/regular_volume.py) | Regular share of the energy surface, `regular_volume.py E seed` |
| [`residue_range.py`](report_numbers/residue_range.py) | Residue of *e* over a range of energies |
| [`ribbon_accuracy.py`](report_numbers/ribbon_accuracy.py) | Accuracy of the transported eigenvectors in `pendulum_helpers.py` |
| [`momentum_equations.py`](report_numbers/momentum_equations.py) | Sign of the coupling term in the momentum equations |

### `report_figures`

Figures in the updated report.

| File | What it does |
|---|---|
| [`near_h_section_plot.py`](report_figures/near_h_section_plot.py) | Long-run section. Run `blank_spike` first |
| [`extent_plot.py`](report_figures/extent_plot.py) | Chaos on the sections spanned by *e* and *h*. Run `h_section` first |

### `independent_check`

Separate check: periodic orbits. A second derivation of the equations from the Lagrangian, used to check the periodic orbits in `multiple_returns`.

| File | What it does |
|---|---|
| [`periodic_orbits.py`](independent_check/periodic_orbits.py) | Closes the orbits in all four coordinates and recalculates their residues |
| [`route_1_5.py`](independent_check/route_1_5.py) | Plots one orbit with sequence 1 5 |

```
python periodic_orbits.py ../multiple_returns/br_a.txt -3.73
```

### `independent_check/return_map`

Separate check: return map. A second return map with its own Taylor-series integrator, sharing no code with the folders above. Only `first_code.cpp` runs the other code, for the comparison.

| File | What it does |
|---|---|
| [`tay.h`](independent_check/return_map/tay.h) | Equations of motion and the integrator |
| [`ret.h`](independent_check/return_map/ret.h) | Return map and crossings of *e* |
| [`newt.h`](independent_check/return_map/newt.h) | Newton search for periodic orbits |
| [`orb.cpp`](independent_check/return_map/orb.cpp) | Brake orbits *h* and *e* |
| [`fit.py`](independent_check/return_map/fit.py) | `fit.py E file` fits their curves and writes the file the programs read |
| [`gen_pts.cpp`](independent_check/return_map/gen_pts.cpp) | Random points of D |
| [`cmp.cpp`](independent_check/return_map/cmp.cpp) | One return of each point |
| [`first_code.cpp`](independent_check/return_map/first_code.cpp) | The same points with the code in `multiple_returns` |
| [`compare.py`](independent_check/return_map/compare.py) | Compares the two |
| [`shares.cpp`](independent_check/return_map/shares.cpp) | Shares of each sequence of returns |
| [`rt.cpp`](independent_check/return_map/rt.cpp) | Share that keeps alternating 1 5 1 5 |
| [`bkm.cpp`](independent_check/return_map/bkm.cpp) | The sets B_1, B_2, B_3 |
| [`liou.cpp`](independent_check/return_map/liou.cpp) | Regular orbits from uniform starts on the energy surface |
| [`ident.cpp`](independent_check/return_map/ident.cpp) | Sequences of chosen starts |
| [`nt.cpp`](independent_check/return_map/nt.cpp) | Periodic orbit from a guess |
| [`scan.cpp`](independent_check/return_map/scan.cpp) | Periodic orbits from random guesses |
| [`cont2.py`](independent_check/return_map/cont2.py) | Follows an orbit in energy |
| [`boxes.cpp`](independent_check/return_map/boxes.cpp) | Tests the horseshoe boxes in ordinary arithmetic |
| [`cover.py`](independent_check/return_map/cover.py) | Joins the verified energy intervals |
