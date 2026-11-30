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

DAY_PER_YEAR = 365.25
RSUN_AU = 0.00465047
RJUP_AU = 0.000477894
MJUP_MSUN = 9.5459e-4

TARGETS = {
    "wasp18": dict(
        search_name="WASP-18", planet="WASP-18 b",
        period_days=0.94145223,
        k=0.1018,
        a_over_rs=3.48,
        incl_deg=83.5,
        ms_msun=1.294, rs_rsun=1.319,
        mp_mjup=10.2, rp_rjup=1.240,
        u1=0.30, u2=0.20,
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
    key = key or DEFAULT_TARGET
    t = dict(TARGETS[key])
    t["key"] = key
    ov = ROOT / "data" / "target_overrides.json"
    if ov.exists():
        t.update(json.loads(ov.read_text()).get(key, {}))
    return t

FIT_STEPS_PER_ORBIT = 2000
BIN_MINUTES = 5.0
FLATTEN_WINDOW = 901
FIT_LIMB_DARKENING = True
FIT_WINDOW_HALF_WIDTHS = 1.5
FIT_BASELINE = True

TEST_VFAC = 0.9
ENERGY_ORBITS = 100
ENERGY_STEPS_PER_ORBIT = 500
CONVERGENCE_ORBITS = 1
CONVERGENCE_STEPS = [200, 400, 800, 1600, 3200]

EULER_COARSE_STEPS = 300

TTV = dict(
    ms=1.0,
    m1_mjup=1.0, a1_au=0.05,
    m2_mjup=1.0, period_ratio=2.05,
    n_orbits=100, steps_per_orbit=500,
    rs_rsun=1.0, rp_rjup=1.0, incl_deg=90.0,
)

COL_SIM = "#E8590C"
COL_DATA = "#1C7ED6"
COL_REF = "#2B8A3E"
COL_GREY = "#868E96"
