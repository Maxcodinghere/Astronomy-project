"""
02_validate_lightcurve.py  ->  figures L1, L2 and results/lightcurve_validation.json

Checks the light-curve code three ways:
  1. depth with no limb darkening  ==  (Rp/Rs)^2
  2. N-body light curve  vs  analytic circular-orbit curve (no n-body code)
  3. (if installed) vs the published `batman` transit model
L1: our curve vs reference + difference.   L2: with vs without limb darkening.
"""
from _common import *
import numpy as np
import matplotlib.pyplot as plt
import config as C
from src.nbody import make_system, run, leapfrog, kepler_a
from src.lightcurve import light_curve, analytic_curve, transit_duration, impact_parameter
from src.plotting import setup_style, save


def nbody_curve(target, u1, u2, steps=C.FIT_STEPS_PER_ORBIT):
    P_yr = target["period_days"] / C.DAY_PER_YEAR
    mp = target["mp_mjup"] * C.MJUP_MSUN
    a = kepler_a(target["ms_msun"] + mp, P_yr)
    rs_au = target["rs_rsun"] * C.RSUN_AU
    m, pos, vel = make_system(target["ms_msun"], [dict(m=mp, a=a)], target["incl_deg"])
    r = run(leapfrog, m, pos, vel, P_yr / steps, steps, energy_every=10 ** 9)
    t_days = r["t"] * C.DAY_PER_YEAR
    return t_days, light_curve(r["pos"], rs_au, target["k"] * rs_au, u1, u2), a / rs_au


def main():
    args = parse_args("Validate the light-curve code")
    T = C.get_target(args.target)
    setup_style()
    P, k = T["period_days"], T["k"]
    t, f_ld, a_rs = nbody_curve(T, T["u1"], T["u2"])
    _, f_0, _ = nbody_curve(T, 0.0, 0.0)
    # centre the transit at t = 0 (time wraps around the orbit)
    ph = ((t + P / 2) % P) - P / 2
    o = np.argsort(ph)
    ph, f_ld, f_0 = ph[o], f_ld[o], f_0[o]

    ref = analytic_curve(ph, P, a_rs, T["incl_deg"], k, T["u1"], T["u2"], t0=0.0)
    out = dict(target=T["planet"], k=k, a_over_rs_from_kepler=a_rs, incl_deg=T["incl_deg"],
               impact_parameter=impact_parameter(a_rs, T["incl_deg"]),
               t14_hours_formula=24 * transit_duration(P, k, a_rs, T["incl_deg"]))
    out["depth_no_limb_darkening"] = float(1 - f_0.min())
    out["k_squared"] = k ** 2
    out["depth_with_limb_darkening"] = float(1 - f_ld.min())
    out["max_abs_diff_vs_analytic"] = float(np.max(np.abs(f_ld - ref)))
    inside = f_ld < 1 - 1e-6
    out["t14_hours_from_simulation"] = float(24 * (ph[inside].max() - ph[inside].min()))
    print(f"depth (no limb darkening) = {out['depth_no_limb_darkening']:.5f}   k^2 = {k**2:.5f}")
    print(f"T14: formula {out['t14_hours_formula']:.3f} h   simulation {out['t14_hours_from_simulation']:.3f} h")
    print(f"max |N-body - analytic| = {out['max_abs_diff_vs_analytic']:.2e}")

    bat = None
    try:
        import batman
        p = batman.TransitParams()
        p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = 0.0, P, k, a_rs, T["incl_deg"], 0.0, 90.0
        p.u, p.limb_dark = [T["u1"], T["u2"]], "quadratic"
        bat = batman.TransitModel(p, ph).light_curve(p)
        out["max_abs_diff_vs_batman"] = float(np.max(np.abs(f_ld - bat)))
        print(f"max |N-body - batman| = {out['max_abs_diff_vs_batman']:.2e}")
    except Exception as e:
        print("batman not available (optional):", e)

    zoom = np.abs(ph) < 0.75 * transit_duration(P, k, a_rs, T["incl_deg"])
    x = ph[zoom] * 24
    # ---- L1 ----
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 8), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.3]))
    a1.plot(x, f_ld[zoom], color=C.COL_SIM, label="Our N-body light curve")
    a1.plot(x, ref[zoom], "--", color=C.COL_REF, label="Analytic circular orbit")
    if bat is not None:
        a1.plot(x, bat[zoom], ":", color="k", label="batman (published model)")
    a1.set_ylabel("Relative flux")
    a1.legend(frameon=False)
    a2.plot(x, (f_ld - ref)[zoom] * 1e6, color=C.COL_SIM, label="vs analytic")
    if bat is not None:
        a2.plot(x, (f_ld - bat)[zoom] * 1e6, color="k", lw=1.5, label="vs batman")
        a2.legend(frameon=False, fontsize=13)
    a2.axhline(0, color=C.COL_GREY, lw=1)
    a2.set_xlabel("Time from mid-transit (hours)")
    a2.set_ylabel("Difference (ppm)")
    save(fig, C.FIG / "L1_lightcurve_validation.png")
    # ---- L2 ----
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(x, f_0[zoom], color=C.COL_GREY, label="No limb darkening")
    ax.plot(x, f_ld[zoom], color=C.COL_SIM, label=f"Limb darkening (u1={T['u1']}, u2={T['u2']})")
    ax.set_xlabel("Time from mid-transit (hours)")
    ax.set_ylabel("Relative flux")
    ax.legend(frameon=False)
    save(fig, C.FIG / "L2_limb_darkening.png")
    save_json(C.RES / "lightcurve_validation.json", out)


if __name__ == "__main__":
    main()
