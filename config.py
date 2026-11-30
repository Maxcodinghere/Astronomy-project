"""
config.py  -  every setting and every number you may need to change, in ONE place.

Units used inside the simulator:  AU, years, solar masses  (so G = 4*pi^2).
TESS times are in days (BTJD = BJD - 2457000), so we convert with DAY_PER_YEAR.

!! The target numbers below are STARTING VALUES from memory/literature.
!! Verify every one on the NASA Exoplanet Archive and write the reference
!! (paper) next to it in your results log before putting it on the poster.
"""
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
DATA_RAW = ROOT / "data" / "raw"
DATA_PROC = ROOT / "data" / "processed"
FIG = ROOT / "figures"
RES = ROOT / "results"
POSTER = ROOT / "poster"
for _p in (DATA_RAW, DATA_PROC, FIG, RES, POSTER):
    _p.mkdir(parents=True, exist_ok=True)

# ---- unit conversions -------------------------------------------------------
DAY_PER_YEAR = 365.25
RSUN_AU = 0.00465047       # 1 solar radius in AU
RJUP_AU = 0.000477894      # 1 Jupiter radius in AU
MJUP_MSUN = 9.5459e-4      # 1 Jupiter mass in solar masses

# ---- candidate targets (VERIFY on the NASA Exoplanet Archive) ----------------
TARGETS = {
    "wasp18": dict(
        search_name="WASP-18", planet="WASP-18 b",
        period_days=0.94145223,   # orbital period
        k=0.1018,                 # Rp / Rs
        a_over_rs=3.48,            # semi-major axis / stellar radius
        incl_deg=83.5,            # orbital inclination
        ms_msun=1.294, rs_rsun=1.319,   # star mass, radius
        mp_mjup=10.2, rp_rjup=1.240,   # planet mass, radius
        u1=0.30, u2=0.20,         # quadratic limb darkening (generic TESS-band guess)
    ),
    "wasp121": dict(
        search_name="WASP-121", planet="WASP-121 b",
        period_days=1.27492,
        k=0.1218, a_over_rs=3.75, incl_deg=89.1,
        ms_msun=1.35, rs_rsun=1.46, mp_mjup=1.18, rp_rjup=1.75,
        u1=0.30, u2=0.20,
    ),
}
DEFAULT_TARGET = "wasp18"


def get_target(key=None):
    """Return the target dict. Values in data/target_overrides.json (written by
    scripts/00_fetch_archive_params.py) replace the defaults above."""
    key = key or DEFAULT_TARGET
    t = dict(TARGETS[key])
    t["key"] = key
    ov = ROOT / "data" / "target_overrides.json"
    if ov.exists():
        t.update(json.loads(ov.read_text()).get(key, {}))
    return t


# ---- simulation settings -------------------------------------------------------
FIT_STEPS_PER_ORBIT = 2000      # leapfrog steps per orbit while fitting
BIN_MINUTES = 5.0               # bin width of the folded TESS data
FLATTEN_WINDOW = 901            # must be odd; 901 x 2 min = 30 h
FIT_LIMB_DARKENING = True      # True = also fit u1, u2 (more freedom)
FIT_WINDOW_HALF_WIDTHS = 1.5
FIT_BASELINE = True

# energy tests (script 01)
TEST_VFAC = 0.9                 # test orbit speed / circular speed (0.9 -> eccentricity ~0.19)
ENERGY_ORBITS = 100             # orbits for the energy-vs-time plot
ENERGY_STEPS_PER_ORBIT = 500    # dt = P / 500
CONVERGENCE_ORBITS = 1          # orbits for the error-vs-dt plot
CONVERGENCE_STEPS = [200, 400, 800, 1600, 3200]

# Euler "coarse" test used in the fit-comparison figure R2
EULER_COARSE_STEPS = 300

# TTV demonstration (script 05) - a HYPOTHETICAL system, say so on the poster
TTV = dict(
    ms=1.0,                     # star mass (Msun)
    m1_mjup=1.0, a1_au=0.05,    # inner planet
    m2_mjup=1.0, period_ratio=2.05,   # outer planet, near a 2:1 resonance
    n_orbits=100, steps_per_orbit=500,
    rs_rsun=1.0, rp_rjup=1.0, incl_deg=90.0,
)

# ---- plot colours (same on every figure = consistent poster) ------------------
COL_SIM = "#E8590C"    # simulation: orange
COL_DATA = "#1C7ED6"   # TESS data: blue
COL_REF = "#2B8A3E"    # reference / analytic: green
COL_GREY = "#868E96"
