"""
04_fit_tess.py  ->  figures R1, R2, results/fit_results.json

Fit the N-body light curve to the folded, binned TESS data.
R1: data + best fit + residuals.
R2: what goes wrong with (a) no limb darkening, (b) a coarse Euler integrator.
Add --synthetic to run on the FAKE practice data.
"""
from _common import *
import numpy as np
import matplotlib.pyplot as plt
import config as C
from src.tess_data import load_csv, fold, bin_curve
from src.fitting import fit_transit, model_flux, chi2_red, derived
from src.nbody import euler
from src.lightcurve import transit_duration
from src.plotting import setup_style, save


def main():
    args = parse_args("Fit the simulation to the data", synthetic=True)
    T = C.get_target(args.target)
    tag = T["key"] + ("_SYNTHETIC" if args.synthetic else "")
    setup_style()
    meta = load_json(C.DATA_PROC / f"{tag}_meta.json")
    t, f, e = load_csv(C.DATA_PROC / f"{tag}_flat.csv")
    P, t0 = T["period_days"], meta["t0_btjd"]
    ph = fold(t, P, t0)
    pc, pm, ps, pn = bin_curve(ph, f, P, C.BIN_MINUTES)
    print(f"{len(pc)} bins; fitting (this takes a minute or two)...")

    # ---- choose the bins used in the fit (window around the transit) ----
    win = np.ones(len(pc), bool)
    half = None
    if C.FIT_WINDOW_HALF_WIDTHS:
        half = C.FIT_WINDOW_HALF_WIDTHS * transit_duration(P, T["k"], T["a_over_rs"], T["incl_deg"])
        win = np.abs(pc) <= half
        print(f"fit window: +/- {half * 24:.2f} h around mid-transit -> {win.sum()} of {len(pc)} bins used")
    fp, fm, fs = pc[win], pm[win], ps[win]

    # 1) fit with the generic limb-darkening values from config.py
    fit_fixed = fit_transit(fp, fm, fs, T, steps=C.FIT_STEPS_PER_ORBIT, baseline=C.FIT_BASELINE)
    print(f"  fixed limb darkening (u1={T['u1']}, u2={T['u2']}): reduced chi-squared = {fit_fixed['chi2_red']:.2f}")
    fit = fit_fixed
    # 2) optionally fit limb darkening too (starting from the fit above)
    if C.FIT_LIMB_DARKENING:
        print("fitting again with limb darkening free...")
        fit = fit_transit(fp, fm, fs, T, steps=C.FIT_STEPS_PER_ORBIT, free_ld=True, baseline=C.FIT_BASELINE,
                          x_start=fit_fixed["params"])
    p, sig = fit["params"], fit["sigma"]
    d = derived(p, T)
    names = ["Rp/Rs", "inclination (deg)", "stellar radius (Rsun)", "T0 shift (days)"]
    if fit["free_ld"]:
        names += ["q1 (limb darkening)", "q2 (limb darkening)"]
    if fit["free_baseline"]:
        names += ["baseline offset b0", "baseline curvature b2"]
    for n_, v, s_ in zip(names, p, sig):
        print(f"  {n_:24s} {v:.5f} +/- {s_:.5f}")
    u1, u2 = fit["u"]
    kw = fit["kw"]

    def model_every_bin(steps=C.FIT_STEPS_PER_ORBIT, **extra):
        """Best-fit model at EVERY bin. The fitted baseline parabola is only trusted inside the
        fit window, so outside it the baseline is held at its value at the window edge."""
        if not fit["free_baseline"]:
            return model_flux(p, T, pc, steps, **kw, **extra)
        b0, b2 = fit["baseline"]
        m0 = model_flux(p[:-2], T, pc, steps, ld=kw["ld"], baseline=False, **extra)
        x = np.abs(pc) * 24.0 / 3.0
        if half is not None:
            x = np.minimum(x, half * 24.0 / 3.0)
        return m0 * (b0 + b2 * x ** 2)

    model_all = model_every_bin()
    chi_win = fit["chi2_red"]
    chi_all = chi2_red(pm, ps, model_all, len(p))
    rms_ppm = float(np.std((fm - model_all[win])) * 1e6)
    depth = model_all.max() - model_all.min()
    if fit["free_baseline"]:
        print(f"  baseline: b0 = {fit['baseline'][0]:.6f} (offset {1e6 * (fit['baseline'][0] - 1):+.0f} ppm), b2 = {fit['baseline'][1]:.2e}")
    print(f"  limb darkening used: u1 = {u1:.3f}, u2 = {u2:.3f}  ({'fitted' if fit['free_ld'] else 'fixed'})")
    print(f"  reduced chi-squared (fit window) = {chi_win:.2f}     (all bins, same model) = {chi_all:.2f}")
    print(f"  residual rms in window = {rms_ppm:.0f} ppm = {100 * rms_ppm * 1e-6 / depth:.2f}% of the transit depth")
    print(f"  a/Rs = {d['a_over_rs']:.3f}   T14 = {d['t14_hours']:.3f} h")

    # ---- R2: variants evaluated at the best-fit parameters (fit window bins) ----
    m_nold = model_flux(p, T, fp, C.FIT_STEPS_PER_ORBIT, u=(0.0, 0.0), **kw)
    m_euler = model_flux(p, T, fp, C.EULER_COARSE_STEPS, method=euler, **kw)
    variants = {"Best fit (leapfrog, limb darkening " + ("fitted)" if fit["free_ld"] else "fixed)"): chi_win,
                "No limb darkening": chi2_red(fm, fs, m_nold, len(p)),
                f"Euler, {C.EULER_COARSE_STEPS} steps/orbit": chi2_red(fm, fs, m_euler, len(p))}
    if fit["free_ld"]:
        variants[f"Generic limb darkening, fixed (u1={T['u1']}, u2={T['u2']})"] = fit_fixed["chi2_red"]
    for k_, v in variants.items():
        print(f"  chi2_red  {k_:40s} {v:.2f}")

    x = pc * 24
    mn_all = model_every_bin(u=(0.0, 0.0))
    me_all = model_every_bin(steps=C.EULER_COARSE_STEPS, method=euler)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.2]))
    a1.errorbar(x, pm, ps, fmt="o", ms=5, color=C.COL_DATA, label="TESS data" if not args.synthetic else "SYNTHETIC data")
    a1.plot(x, model_all, color=C.COL_SIM, label="N-body model (best fit)")
    a1.set_ylabel("Relative flux"); a1.legend(frameon=False, loc="lower right")
    a2.errorbar(x, (pm - model_all) * 1e6, ps * 1e6, fmt="o", ms=4, color=C.COL_DATA)
    a2.axhline(0, color=C.COL_GREY, lw=1)
    if half is not None:
        for a_ in (a1, a2):
            a_.axvline(-half * 24, color=C.COL_GREY, ls="--", lw=1.2)
            a_.axvline(half * 24, color=C.COL_GREY, ls="--", lw=1.2)
        a2.text(0, a2.get_ylim()[1] * 0.75, "fit window", ha="center", color=C.COL_GREY, fontsize=14)
    a2.set_xlabel("Time from mid-transit (hours)"); a2.set_ylabel("Residual (ppm)")
    save(fig, C.FIG / f"R1_fit_{tag}.png")

    fig, ax = plt.subplots(figsize=(10, 6.5))
    ax.errorbar(x, pm, ps, fmt="o", ms=4, color=C.COL_DATA, label="Data", zorder=1)
    ax.plot(x, model_all, color=C.COL_SIM, label="Best fit")
    ax.plot(x, mn_all, "--", color=C.COL_GREY, label=f"No limb darkening (χ²ᵣ={variants['No limb darkening']:.1f})")
    ax.plot(x, me_all, ":", color="#C92A2A", label=f"Euler, coarse (χ²ᵣ={variants[f'Euler, {C.EULER_COARSE_STEPS} steps/orbit']:.1f})")
    if half is not None:
        ax.set_xlim(-2.2 * half * 24, 2.2 * half * 24)
    ax.set_xlabel("Time from mid-transit (hours)"); ax.set_ylabel("Relative flux")
    ax.legend(frameon=False, fontsize=14, loc="lower right")
    save(fig, C.FIG / f"R2_model_variants_{tag}.png")

    save_json(C.RES / f"fit_results_{tag}.json", dict(
        target=T["planet"], synthetic=bool(args.synthetic), n_bins=len(pc), n_bins_fit=int(win.sum()), bin_minutes=C.BIN_MINUTES,
        names=names, best_fit=p, sigma=sig, start_values=fit["start"], chi2_red=chi_win, chi2_red_all_bins=chi_all,
        fit_window=dict(half_width_hours=(None if half is None else half * 24), n_bins_used=int(win.sum()), rms_ppm=rms_ppm,
                        rms_percent_of_depth=100 * rms_ppm * 1e-6 / depth),
        derived=d, archive_values=dict(period_days=P, k=T["k"], a_over_rs=T["a_over_rs"], incl_deg=T["incl_deg"],
                                       rs_rsun=T["rs_rsun"], k_squared=T["k"] ** 2),
        baseline=dict(fitted=fit["free_baseline"], b0=fit["baseline"][0], b2=fit["baseline"][1]),
        limb_darkening=dict(fitted=fit["free_ld"], u1=u1, u2=u2, chi2_red_fixed_generic=fit_fixed["chi2_red"]),
        variants_chi2_red=variants, meta=meta))


if __name__ == "__main__":
    main()
