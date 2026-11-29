"""
lightcurve.py  -  turn positions into brightness.

The star's brightness drops by the light the planet covers. The star is darker
near its edge (limb darkening), so we add up the light ring by ring.
"""
import numpy as np


def transit_flux(d, rp, rs, u1=0.3, u2=0.2, n=300):
    """Relative flux (1 = no transit) for planet-star centre distance d.
    d, rp, rs share one unit. Quadratic limb darkening I(mu)=1-u1(1-mu)-u2(1-mu)^2."""
    r = (np.arange(n) + 0.5) / n * rs
    dr = rs / n
    mu = np.sqrt(1 - (r / rs) ** 2)
    I = 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2
    w = I * 2 * np.pi * r * dr                        # light carried by each ring
    d = np.maximum(np.atleast_1d(np.asarray(d, float)), 1e-12)[:, None]
    rr = r[None, :]
    c = (rr ** 2 + d ** 2 - rp ** 2) / (2 * rr * d)
    frac = np.where(np.abs(d - rr) < rp, np.arccos(np.clip(c, -1, 1)) / np.pi, 0.0)
    frac = np.where(rr <= rp - d, 1.0, frac)          # ring completely hidden
    return 1 - np.sum(w * frac, axis=1) / np.sum(w)


def light_curve(pos, rs_au, rp_au, u1=0.3, u2=0.2):
    """Flux at every stored time step. pos: (T,N,3); body 0 = star, body 1 = planet
    (observer along +x; sky plane = y-z)."""
    dy = pos[:, 1, 1] - pos[:, 0, 1]
    dz = pos[:, 1, 2] - pos[:, 0, 2]
    d = np.hypot(dy, dz)
    front = (pos[:, 1, 0] - pos[:, 0, 0]) > 0         # planet between star and us
    flux = np.ones(len(d))
    sel = front & (d < rs_au + rp_au)                 # only these points can transit
    if np.any(sel):
        flux[sel] = transit_flux(d[sel], rp_au, rs_au, u1, u2)
    return flux


def analytic_curve(t_days, period_days, a_over_rs, incl_deg, k, u1=0.3, u2=0.2, t0=0.0):
    """Reference curve for a circular orbit with NO n-body code (used to validate
    the simulator). Distances in stellar radii."""
    th = 2 * np.pi * (np.asarray(t_days) - t0) / period_days
    inc = np.radians(incl_deg)
    d = a_over_rs * np.sqrt(np.sin(th) ** 2 + (np.cos(th) * np.cos(inc)) ** 2)
    front = np.cos(th) > 0
    flux = np.ones(len(th))
    sel = front & (d < 1 + k)
    if np.any(sel):
        flux[sel] = transit_flux(d[sel], k, 1.0, u1, u2)
    return flux


def impact_parameter(a_over_rs, incl_deg):
    return a_over_rs * np.cos(np.radians(incl_deg))


def transit_duration(period_days, k, a_over_rs, incl_deg):
    """Total transit duration T14 in days (circular orbit)."""
    b = impact_parameter(a_over_rs, incl_deg)
    arg = np.sqrt(max((1 + k) ** 2 - b ** 2, 0.0)) / (a_over_rs * np.sin(np.radians(incl_deg)))
    return period_days / np.pi * np.arcsin(min(arg, 1.0))
