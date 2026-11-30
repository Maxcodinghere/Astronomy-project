Project: **Building an N-Body Simulator to Generate Transit Light Curves and Compare Them With TESS Data**
(Astronomy and Astrophysics 203-SNM-AB, Major Project)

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

## What every script produces

- `results/energy_results.json` - energy and angular-momentum errors, convergence slopes
- `results/lightcurve_validation.json` - depth, duration, differences vs references
- `data/processed/<target>_meta.json` - TESS sectors, cadence, T0, number of points, download time
- `results/fit_results_<target>.json` - best-fit values, uncertainties, reduced chi-squared, derived a/Rs, T14, b
- `results/ttv_results.json` - TTV amplitude, control run, energy check

