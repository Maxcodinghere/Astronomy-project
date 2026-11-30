# !!! SYNTHETIC (fake) practice results - do NOT put these on the poster !!!

# Results tables for WASP-18 b

## Target system (starting values - verify each on the NASA Exoplanet Archive and add the reference)

| Item | Value |
|---|---|
| Planet | WASP-18 b |
| Orbital period (days) | 0.94145223 |
| Rp/Rs | 0.097 |
| a/Rs | 3.5 |
| Inclination (deg) | 84.5 |
| Stellar mass (Msun) | 1.24 |
| Stellar radius (Rsun) | 1.23 |
| Planet mass (Mjup) | 10.4 |
| Planet radius (Rjup) | 1.24 |
| Limb darkening u1, u2 | 0.3, 0.2 |

## Data used

| Item | Value |
|---|---|
| TESS sectors | [] |
| Cadence (min) | 1.9999999999708962 |
| Raw points | 19440 |
| Points after cleaning | 19440 |
| Transits covered | 29 |
| Out-of-transit scatter | 0.0005428936703762557 |
| Mid-transit time T0 (BTJD) | 1000.280082038425 |
| Download/processing time (UTC) | 2026-11-29T04:01:34+00:00 |

## Integrator tests (test orbit slightly eccentric)

| Integrator | Final energy error (dt=P/500, 100 orbits) | Final angular-momentum error | Slope of error vs dt |
|---|---|---|---|
| Euler | 8.19e-01 | 1.01e+00 | 0.79 |
| Leapfrog | 3.04e-06 | 1.13e-14 | 2.00 |
| RK4 | 7.18e-08 | 2.65e-08 | 3.95 |

## Light-curve validation

| Check | Value |
|---|---|
| Depth, no limb darkening | 0.00941 (k² = 0.00941) |
| Depth, with limb darkening | 0.01065 |
| Duration T14: formula / simulation (h) | 2.162 / 2.147 |
| Max difference vs analytic curve | 5.1e-06 |

## Fit results (table T1)

| Parameter | Archive value | Our best fit | Difference (%) |
|---|---|---|---|
| Period (days) | 0.94145223 | fixed | |
| Rp/Rs | 0.097 | 0.09703 ± 0.00010 | +0.03 |
| a/Rs | 3.5 | 3.484 | -0.47 |
| Inclination (deg) | 84.5 | 84.34 ± 0.22 | -0.18 |
| Transit depth (≈ k²) | 0.00941 | 0.00942 | +0.07 |
| Transit duration T14 (h) | | 2.196 | |
| Impact parameter b | | 0.343 | |
| T0 shift (days) | | 0.00230 ± 0.00006 | |
| Reduced chi-squared | | 0.92 | |

| Model variant | Reduced chi-squared |
|---|---|
| Best fit (leapfrog, limb darkening) | 0.92 |
| No limb darkening | 18.22 |
| Euler, 300 steps/orbit | 881.97 |

## TTV demonstration (hypothetical system)

| Item | Value |
|---|---|
| Star mass (Msun) | 1.0 |
| Planet 1: mass (Mjup), a (AU) | 1.0, 0.05 |
| Planet 2: mass (Mjup), period ratio | 1.0, 2.05 |
| Transits measured | 101 |
| TTV amplitude (minutes) | 125.1 |
| Control run, largest shift (minutes) | 0.00003 |