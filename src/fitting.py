"""
fitting.py  -  fit the N-body light curve to (folded, binned) TESS data.

Free parameters:  k = Rp/Rs,  inclination,  stellar radius (-> a/Rs),  T0 shift,
and (optionally) the two limb-darkening coefficients.
and (optionally) a local baseline  b0 + b2 * x^2  (x = hours from mid-transit / 3) that soaks up
the star's slow out-of-transit brightness variation (orbital phase curve, ellipsoidal
distortion) near the transit; the model flux is multiplied by this baseline.
The period and the masses are held fixed; a comes from Kepler's third law.

Limb darkening is fitted through Kipping's (2013) q1, q2 (both between 0 and 1), which
always give physically sensible u1, u2:   u1 = 2*sqrt(q1)*q2,   u2 = sqrt(q1)*(1 - 2*q2)
"""
import numpy as np
from scipy.optimize import least_squares
from config import DAY_PER_YEAR, RSUN_AU, MJUP_MSUN
from .nbody import make_system, run, leapfrog, kepler_a
from .lightcurve import light_curve, transit_duration, impact_parameter


def ld_from_q(q1, q2):
    r = np.sqrt(q1)
    return 2 * r * q2, r * (1 - 2 * q2)


def q_from_ld(u1, u2):
    s = u1 + u2
    return s ** 2, (u1 / (2 * s) if s > 0 else 0.5)


def split_params(params, target, ld=False, baseline=False):
    """params = [k, incl, rs_rsun, dt0] + [q1, q2] if ld + [b0, b2] if baseline."""
    k, incl, rs, dt0 = params[:4]
    i = 4
    if ld:
        u1, u2 = ld_from_q(params[i], params[i + 1]); i += 2
    else:
        u1, u2 = target["u1"], target["u2"]
    b0, b2 = (params[i], params[i + 1]) if baseline else (1.0, 0.0)
    return k, incl, rs, dt0, u1, u2, b0, b2


def model_flux(params, target, phase_days, steps=2000, method=leapfrog, u=None, ld=False, baseline=False):
    """Simulate ONE orbit and read off the flux at the requested phases (days).
    `u=(u1,u2)` overrides the limb darkening (e.g. (0,0) to switch it off)."""
    k, incl, rs_rsun, dt0, u1, u2, b0, b2 = split_params(params, target, ld, baseline)
    if u is not None:
        u1, u2 = u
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
    x = np.asarray(phase_days) * 24.0 / 3.0
    return np.interp(tau, t_days[:-1], flux[:-1], period=P_d) * (b0 + b2 * x ** 2)


def chi2_red(flux, err, model, n_free):
    r = (flux - model) / err
    return float(np.sum(r ** 2) / max(len(flux) - n_free, 1))


def derived(params, target):
    """a/Rs, impact parameter, depth-like quantity and T14 for a parameter set."""
    k, incl, rs_rsun = params[0], params[1], params[2]
    P_yr = target["period_days"] / DAY_PER_YEAR
    a = kepler_a(target["ms_msun"] + target["mp_mjup"] * MJUP_MSUN, P_yr)
    a_rs = a / (rs_rsun * RSUN_AU)
    return dict(a_over_rs=a_rs, a_au=a, b=impact_parameter(a_rs, incl), k_squared=k ** 2,
                t14_hours=24 * transit_duration(target["period_days"], k, a_rs, incl))


def fit_transit(phase, flux, err, target, steps=2000, verbose=True, free_ld=False, baseline=False, x_start=None):
    rs0 = target["rs_rsun"]
    x0 = [target["k"], target["incl_deg"], rs0, 0.0]
    lo = [0.01, 60.0, 0.5 * rs0, -0.05]
    hi = [0.50, 90.0, 2.0 * rs0, 0.05]
    sc = [0.01, 1.0, 0.1, 0.001]
    if x_start is not None:
        x0[:4] = list(x_start[:4])
    if free_ld:
        x0 += list(q_from_ld(target["u1"], target["u2"]))
        lo += [0.0, 0.0]; hi += [1.0, 1.0]; sc += [0.1, 0.1]
    if baseline:
        x0 += [1.0, 0.0]
        lo += [0.99, -0.01]; hi += [1.01, 0.01]; sc += [1e-4, 1e-4]
    x0, lo, hi = np.array(x0), np.array(lo), np.array(hi)
    kw = dict(ld=free_ld, baseline=baseline)

    def resid(p):
        return (flux - model_flux(p, target, phase, steps, **kw)) / err

    sol = least_squares(resid, x0, bounds=(lo, hi), x_scale=sc,
                        diff_step=1e-3, verbose=2 if verbose else 0)
    n_free = len(x0)
    mod = model_flux(sol.x, target, phase, steps, **kw)
    c2 = chi2_red(flux, err, mod, n_free)
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * max(c2, 1.0)
        sig = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        sig = np.full(n_free, np.nan)
    sp = split_params(sol.x, target, free_ld, baseline)
    return dict(params=sol.x, sigma=sig, chi2_red=c2, model=mod, start=x0, u=sp[4:6], baseline=(sp[6], sp[7]),
                free_ld=free_ld, free_baseline=baseline, kw=kw, success=bool(sol.success))
