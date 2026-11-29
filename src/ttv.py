"""ttv.py - transit timing variations from a two-planet N-body run."""
import numpy as np
from config import DAY_PER_YEAR, MJUP_MSUN
from .nbody import make_system, run, leapfrog, kepler_a


def transit_times(t_years, pos, planet=1):
    """Times (days) when `planet` crosses the star's line of sight while in front
    of it (= mid-transit for a circular orbit). Linear interpolation between steps."""
    dy = pos[:, planet, 1] - pos[:, 0, 1]
    front = (pos[:, planet, 0] - pos[:, 0, 0]) > 0
    out = []
    for i in range(len(dy) - 1):
        if front[i] and dy[i] < 0 <= dy[i + 1]:
            out.append(t_years[i] + (t_years[i + 1] - t_years[i]) * (-dy[i]) / (dy[i + 1] - dy[i]))
    return np.array(out) * DAY_PER_YEAR


def simulate_ttv(cfg, m2_mjup=None, steps_per_orbit=None):
    """Run the two-planet system; returns transit times of the INNER planet (days)."""
    ms = cfg["ms"]
    m1 = cfg["m1_mjup"] * MJUP_MSUN
    m2 = (cfg["m2_mjup"] if m2_mjup is None else m2_mjup) * MJUP_MSUN
    a1 = cfg["a1_au"]
    P1 = np.sqrt(a1 ** 3 / (ms + m1))                       # years
    P2 = cfg["period_ratio"] * P1
    a2 = kepler_a(ms + m2, P2)
    spo = steps_per_orbit or cfg["steps_per_orbit"]
    m, pos, vel = make_system(ms, [dict(m=m1, a=a1, phase=-0.3), dict(m=m2, a=a2, phase=1.0)],
                              cfg["incl_deg"])
    n = int(cfg["n_orbits"] * spo)
    res = run(leapfrog, m, pos, vel, P1 / spo, n, store_every=1, energy_every=max(n // 50, 1))
    tt = transit_times(res["t"], res["pos"], planet=1)
    return tt, P1 * DAY_PER_YEAR, a2, res


def observed_minus_calculated(tt):
    """Fit a straight line (constant period) to transit times; return residuals in minutes."""
    n = np.arange(len(tt))
    coef = np.polyfit(n, tt, 1)
    return n, (tt - np.polyval(coef, n)) * 1440.0, coef[0]
