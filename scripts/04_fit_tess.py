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

    fit = fit_transit(pc, pm, ps, T, steps=C.FIT_STEPS_PER_ORBIT)
    p, sig = fit["params"], fit["sigma"]
    d = derived(p, T)
    names = ["Rp/Rs", "inclination (deg)", "stellar radius (Rsun)", "T0 shift (days)"]
    for n_, v, s_ in zip(names, p, sig):
        print(f"  {n_:24s} {v:.5f} +/- {s_:.5f}")
    print(f"  reduced chi-squared = {fit['chi2_red']:.2f}   a/Rs = {d['a_over_rs']:.3f}   T14 = {d['t14_hours']:.3f} h")

    # ---- R2: variants evaluated at the best-fit parameters ----
    m_nold = model_flux(p, T, pc, C.FIT_STEPS_PER_ORBIT, u=(0.0, 0.0))
    m_euler = model_flux(p, T, pc, C.EULER_COARSE_STEPS, method=euler)
    variants = {"Best fit (leapfrog, limb darkening)": fit["chi2_red"],
                "No limb darkening": chi2_red(pm, ps, m_nold, 4),
                f"Euler, {C.EULER_COARSE_STEPS} steps/orbit": chi2_red(pm, ps, m_euler, 4)}
    for k_, v in variants.items():
        print(f"  chi2_red  {k_:40s} {v:.2f}")

    x = pc * 24
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.2]))
    a1.errorbar(x, pm, ps, fmt="o", ms=5, color=C.COL_DATA, label="TESS data" if not args.synthetic else "SYNTHETIC data")
    a1.plot(x, fit["model"], color=C.COL_SIM, label="N-body model (best fit)")
    a1.set_ylabel("Relative flux"); a1.legend(frameon=False, loc="lower right")
    a2.errorbar(x, (pm - fit["model"]) * 1e6, ps * 1e6, fmt="o", ms=4, color=C.COL_DATA)
    a2.axhline(0, color=C.COL_GREY, lw=1)
    a2.set_xlabel("Time from mid-transit (hours)"); a2.set_ylabel("Residual (ppm)")
    save(fig, C.FIG / f"R1_fit_{tag}.png")

    fig, ax = plt.subplots(figsize=(10, 6.5))
    ax.errorbar(x, pm, ps, fmt="o", ms=4, color=C.COL_DATA, label="Data", zorder=1)
    ax.plot(x, fit["model"], color=C.COL_SIM, label="Best fit")
    ax.plot(x, m_nold, "--", color=C.COL_GREY, label=f"No limb darkening (χ²ᵣ={variants['No limb darkening']:.1f})")
    ax.plot(x, m_euler, ":", color="#C92A2A", label=f"Euler, coarse (χ²ᵣ={variants[f'Euler, {C.EULER_COARSE_STEPS} steps/orbit']:.1f})")
    ax.set_xlabel("Time from mid-transit (hours)"); ax.set_ylabel("Relative flux")
    ax.legend(frameon=False, fontsize=14, loc="lower right")
    save(fig, C.FIG / f"R2_model_variants_{tag}.png")

    save_json(C.RES / f"fit_results_{tag}.json", dict(
        target=T["planet"], synthetic=bool(args.synthetic), n_bins=len(pc), bin_minutes=C.BIN_MINUTES,
        names=names, best_fit=p, sigma=sig, start_values=fit["start"], chi2_red=fit["chi2_red"],
        derived=d, archive_values=dict(period_days=P, k=T["k"], a_over_rs=T["a_over_rs"], incl_deg=T["incl_deg"],
                                       rs_rsun=T["rs_rsun"], k_squared=T["k"] ** 2),
        variants_chi2_red=variants, meta=meta))


if __name__ == "__main__":
    main()
