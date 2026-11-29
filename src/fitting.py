"""
fitting.py  -  fit the N-body light curve to (folded, binned) TESS data.

Free parameters:  k = Rp/Rs,  inclination,  stellar radius (-> a/Rs),  T0 shift.
The period and the masses are held fixed; a comes from Kepler's third law.
"""
import numpy as np
from scipy.optimize import least_squares
from config import DAY_PER_YEAR, RSUN_AU, MJUP_MSUN
from .nbody import make_system, run, leapfrog, kepler_a
from .lightcurve import light_curve, transit_duration, impact_parameter


def model_flux(params, target, phase_days, steps=2000, method=leapfrog, u=None):
    """Simulate ONE orbit and read off the flux at the requested phases (days)."""
    k, incl, rs_rsun, dt0 = params
    u1, u2 = u if u is not None else (target["u1"], target["u2"])
    P_d = target["period_days"]
    P_yr = P_d / DAY_PER_YEAR
    ms = target["ms_msun"]
    mp = target["mp_mjup"] * MJUP_MSUN
    a = kepler_a(ms + mp, P_yr)
    rs_au = rs_rsun * RSUN_AU
    m, pos, vel = make_system(ms, [dict(m=mp, a=a)], incl)
    res = run(method, m, pos, vel, P_yr / steps, steps, store_every=1, energy_every=10 ** 9)
    flux = light_curve(res["pos"], rs_au, k * rs_au, u1, u2)
    t_days = res["t"] * DAY_PER_YEAR
    tau = (np.asarray(phase_days) - dt0) % P_d
    return np.interp(tau, t_days[:-1], flux[:-1], period=P_d)


def chi2_red(flux, err, model, n_free):
    r = (flux - model) / err
    return float(np.sum(r ** 2) / max(len(flux) - n_free, 1))


def derived(params, target):
    """a/Rs, impact parameter, depth-like quantity and T14 for a parameter set."""
    k, incl, rs_rsun, _ = params
    P_yr = target["period_days"] / DAY_PER_YEAR
    a = kepler_a(target["ms_msun"] + target["mp_mjup"] * MJUP_MSUN, P_yr)
    a_rs = a / (rs_rsun * RSUN_AU)
    return dict(a_over_rs=a_rs, a_au=a, b=impact_parameter(a_rs, incl), k_squared=k ** 2,
                t14_hours=24 * transit_duration(target["period_days"], k, a_rs, incl))


def fit_transit(phase, flux, err, target, steps=2000, verbose=True):
    rs0 = target["rs_rsun"]
    x0 = np.array([target["k"], target["incl_deg"], rs0, 0.0])
    lo = np.array([0.01, 60.0, 0.5 * rs0, -0.05])
    hi = np.array([0.50, 90.0, 2.0 * rs0, 0.05])

    def resid(p):
        return (flux - model_flux(p, target, phase, steps)) / err

    sol = least_squares(resid, x0, bounds=(lo, hi), x_scale=[0.01, 1.0, 0.1, 0.001],
                        diff_step=1e-3, verbose=2 if verbose else 0)
    n_free = len(x0)
    mod = model_flux(sol.x, target, phase, steps)
    c2 = chi2_red(flux, err, mod, n_free)
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * max(c2, 1.0)
        sig = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        sig = np.full(n_free, np.nan)
    return dict(params=sol.x, sigma=sig, chi2_red=c2, model=mod, start=x0, success=bool(sol.success))
