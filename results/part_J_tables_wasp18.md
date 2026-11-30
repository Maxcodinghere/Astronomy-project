# Results tables for WASP-18 b

## Target system (starting values - verify each on the NASA Exoplanet Archive and add the reference)

| Item | Value |
|---|---|
| Planet | WASP-18 b |
| Orbital period (days) | 0.94145223 |
| Rp/Rs | 0.1018 |
| a/Rs | 3.48 |
| Inclination (deg) | 83.5 |
| Stellar mass (Msun) | 1.294 |
| Stellar radius (Rsun) | 1.319 |
| Planet mass (Mjup) | 10.2 |
| Planet radius (Rjup) | 1.24 |
| Limb darkening u1, u2 | 0.3, 0.2 |

## Data used

| Item | Value |
|---|---|
| TESS sectors | [2, 3, 29, 30, 69, 96, 103, 104, 105, 106] |
| Cadence (min) | 2.0000419893767685 |
| Raw points | 151222 |
| Points after cleaning | 151222 |
| Transits covered | 224 |
| Out-of-transit scatter | 0.0006265470879035385 |
| Mid-transit time T0 (BTJD) | 1354.4574909562443 |
| Download/processing time (UTC) | 2026-11-30T01:41:21+00:00 |

## Integrator tests (test orbit slightly eccentric)

| Integrator | Final energy error (dt=P/500, 100 orbits) | Final angular-momentum error | Slope of error vs dt |
|---|---|---|---|
| Euler | 8.19e-01 | 1.01e+00 | 0.79 |
| Leapfrog | 3.04e-06 | 3.77e-15 | 2.00 |
| RK4 | 7.18e-08 | 2.65e-08 | 3.95 |

## Light-curve validation

| Check | Value |
|---|---|
| Depth, no limb darkening | 0.01037 (k² = 0.01036) |
| Depth, with limb darkening | 0.01167 |
| Duration T14: formula / simulation (h) | 2.274 / 2.259 |
| Max difference vs analytic curve | 5.7e-06 |

## Fit results (table T1)

| Parameter | Archive value | Our best fit | Difference (%) |
|---|---|---|---|
| Period (days) | 0.94145223 | fixed | |
| Rp/Rs | 0.1018 | 0.09795 ± 0.00011 | -3.78 |
| a/Rs | 3.48 | 3.375 | -3.02 |
| Inclination (deg) | 83.5 | 82.53 ± 0.06 | -1.16 |
| Transit depth (≈ k²) | 0.01036 | 0.00959 | -7.42 |
| Transit duration T14 (h) | | 2.197 | |
| Impact parameter b | | 0.439 | |
| T0 shift (days) | | 0.00069 ± 0.00002 | |
| Limb darkening u1 (fitted) | 0.3 | 0.270 | |
| Limb darkening u2 (fitted) | 0.2 | 0.208 | |
| Baseline offset b0 (ppm from 1) | 1 | -337 | |
| Baseline curvature b2 | 0 | 2.21e-04 | |
| Reduced chi-squared (fit window) | | 1.19 | |
| Fit window (hours either side of mid-transit) | | 3.26 (79 of 272 bins) | |
| Reduced chi-squared (all bins, same model) | | 40.55 | |
| Residual rms in fit window (ppm; % of depth) | | 31 (0.28%) | |

| Model variant | Reduced chi-squared |
|---|---|
| Best fit (leapfrog, limb darkening fitted) | 1.19 |
| No limb darkening | 212.60 |
| Euler, 300 steps/orbit | 15420.39 |
| Generic limb darkening, fixed (u1=0.3, u2=0.2) | 1.60 |

## TTV demonstration (hypothetical system)

| Item | Value |
|---|---|
| Star mass (Msun) | 1.0 |
| Planet 1: mass (Mjup), a (AU) | 1.0, 0.05 |
| Planet 2: mass (Mjup), period ratio | 1.0, 2.05 |
| Transits measured | 101 |
| TTV amplitude (minutes) | 125.1 |
| Control run, largest shift (minutes) | 0.00003 |