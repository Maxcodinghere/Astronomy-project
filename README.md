# Exoplanet N-Body Transit Simulator - complete project code

Project: **Building an N-Body Simulator to Generate Transit Light Curves and Compare Them With TESS Data**
(Astronomy and Astrophysics 203-SNM-AB, Major Project)

This folder produces every figure, table and number needed for the poster.

## Folder structure

```
exoplanet_nbody/
├── README.md                     this file
├── requirements.txt              Python packages to install
├── config.py                     ALL settings + target star numbers (edit here)
├── run_all.py                    runs every step in order
├── src/                          the reusable code (the "simulator")
│   ├── nbody.py                  gravity, Euler / leapfrog / RK4, orbit set-up, energy checks
│   ├── lightcurve.py             blocked light, limb darkening, transit duration, analytic reference
│   ├── tess_data.py              download, clean (flatten), fold, bin; fake practice data
│   ├── fitting.py                simulate one orbit -> model flux; least-squares fit; chi-squared
│   ├── ttv.py                    transit times and observed-minus-calculated for two planets
│   └── plotting.py               one poster-friendly plot style
├── scripts/                      one script per step
│   ├── 00_fetch_archive_params.py   (optional) planet numbers from NASA Exoplanet Archive
│   ├── 01_energy_tests.py        -> E1, E2   integrator accuracy
│   ├── 02_validate_lightcurve.py -> L1, L2   light curve vs analytic + batman
│   ├── 03_get_tess_data.py       -> D1, D2, D3   real TESS data (or --synthetic)
│   ├── 04_fit_tess.py            -> R1, R2   fit + residuals + model variants
│   ├── 05_ttv_demo.py            -> M1   two-planet transit timing variations
│   ├── 06_make_schematics.py     -> S1, S2, S3, S4   explanatory diagrams
│   ├── 07_summary_and_qr.py      -> results tables (Part J) + QR codes
│   └── 08_live_display.py        interactive animation with sliders (show beside the poster)
├── data/
│   ├── raw/                      downloaded / generated light curves (CSV)
│   └── processed/                flattened light curves + meta JSON (T0, sectors, date)
├── figures/                      all PNG figures (300 dpi) land here
├── results/                      JSON numbers + Markdown tables land here
└── poster/                       QR codes and the live-display screenshot land here
```

## Setup (once)

```
pip install -r requirements.txt
```
Optional extras for checks: `pip install batman-package astroquery`.

## Run

1. **Test everything offline first** with fake data (about 1 minute):
   `python run_all.py --synthetic`
   Files from this run have SYNTHETIC in their names. Never put them on the poster.
2. **Choose your target** in `config.py` (`DEFAULT_TARGET`, or `--target wasp121`).
   Verify every number against the NASA Exoplanet Archive and note the reference.
   Optional: `python scripts/00_fetch_archive_params.py` writes archive values to `data/target_overrides.json`.
3. **Real run** (needs internet for the TESS download):
   `python run_all.py`
4. Look at the figures. Check that the folded light curve (D3) shows one clean transit.
5. `python scripts/07_summary_and_qr.py --link simulation=<url> --link code=<url>`
   makes QR codes in `poster/` and the tables in `results/part_J_tables_<target>.md`.
6. `python scripts/08_live_display.py` is the live simulation for the poster table.

## Figure and data map (what goes where on the poster)

| ID | File | What it shows | Poster panel |
|---|---|---|---|
| S1 | figures/S1_transit_schematic.png | transit + dip | 2 |
| S2 | figures/S2_orbit_geometry.png | inclination, impact parameter | 2 |
| S3 | figures/S3_code_flowchart.png | how the code works | 3 |
| S4 | figures/S4_hero_orbit_and_lightcurve.png | hero image | 1 |
| E1, E2 | figures/E1_*.png, E2_*.png | integrator accuracy | 3 and 4 |
| L1, L2 | figures/L1_*.png, L2_*.png | light-curve validation, limb darkening | 3 |
| D1-D3 | figures/D*_<target>.png | raw, flattened, folded data | 3 |
| R1, R2 | figures/R1_*.png, R2_*.png | fit, model variants | 4 |
| M1 | figures/M1_ttv.png | transit timing variations | 4 |
| T1 | results/part_J_tables_<target>.md | fit table, all numbers | 4 |

## What every script produces (numbers for your Data and Results Log)

- `results/energy_results.json` - energy and angular-momentum errors, convergence slopes
- `results/lightcurve_validation.json` - depth, duration, differences vs references
- `data/processed/<target>_meta.json` - TESS sectors, cadence, T0, number of points, download time
- `results/fit_results_<target>.json` - best-fit values, uncertainties, reduced chi-squared, derived a/Rs, T14, b
- `results/ttv_results.json` - TTV amplitude, control run, energy check

## Honest notes (read before the poster)

- **Tested here:** the simulator, integrators, light curve (matches batman to about 1e-5), TTV code, fitting, plots, QR codes and live-display frame, all on fake data.
- **NOT tested here (no internet in the build environment):** the real TESS download in `03_get_tess_data.py` (lightkurve calls) and `00_fetch_archive_params.py`. If lightkurve changes its interface, the error message will point to the line; the docs are at lightkurve.github.io.
- Real data will not fit as perfectly as the fake data. A reduced chi-squared above 1 is normal; explain what the model leaves out (stellar variability, tidal distortion and the phase curve of a hot Jupiter, a simple limb-darkening law, no eccentricity). Report what you get.
- The target numbers in `config.py` are starting values. Replace and cite them.
- The TTV system is made up. Label it "hypothetical" on the poster.
- Expected integrator results (figure E1/E2): Euler's energy error grows until it saturates, leapfrog's stays bounded and wobbles (slope about 2), RK4 is far more accurate per step but drifts slowly (slope about 4). The measured Euler slope is below 1 because its error saturates; say so if you quote it.
- You must be able to explain every line of this code. Read each file, change a number and see what happens, and cite lightkurve, the TESS mission/MAST, the NASA Exoplanet Archive and any paper whose values you use in your Resource List.
