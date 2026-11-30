"""
07_summary_and_qr.py  ->  results/part_J_tables.md  and  poster/qr_*.png

Collects every number from the results/*.json files into copy-paste tables
(for your Data and Results Log and for poster table T1), and makes QR codes.

  python 07_summary_and_qr.py
  python 07_summary_and_qr.py --synthetic            (summary of the FAKE practice run)
  python 07_summary_and_qr.py --link simulation=https://... --link code=https://...
"""
from _common import *
import argparse
import config as C


def pct(a, b):
    return "" if (a in (None, 0) or b is None) else f"{100 * (b - a) / a:+.2f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default=None)
    ap.add_argument("--synthetic", action="store_true")
    ap.add_argument("--link", action="append", default=[], help="name=url (repeatable)")
    args = ap.parse_args()
    T = C.get_target(args.target)
    tag = T["key"] + ("_SYNTHETIC" if args.synthetic else "")
    L = []
    w = L.append
    if args.synthetic:
        w("# !!! SYNTHETIC (fake) practice results - do NOT put these on the poster !!!\n")
    w(f"# Results tables for {T['planet']}\n")
    w("## Target system (starting values - verify each on the NASA Exoplanet Archive and add the reference)\n")
    w("| Item | Value |\n|---|---|")
    for lab, v in [("Planet", T["planet"]), ("Orbital period (days)", T["period_days"]), ("Rp/Rs", T["k"]),
                   ("a/Rs", T["a_over_rs"]), ("Inclination (deg)", T["incl_deg"]),
                   ("Stellar mass (Msun)", T["ms_msun"]), ("Stellar radius (Rsun)", T["rs_rsun"]),
                   ("Planet mass (Mjup)", T["mp_mjup"]), ("Planet radius (Rjup)", T["rp_rjup"]),
                   ("Limb darkening u1, u2", f"{T['u1']}, {T['u2']}")]:
        w(f"| {lab} | {v} |")
    meta_p = C.DATA_PROC / f"{tag}_meta.json"
    if meta_p.exists():
        m = load_json(meta_p)
        w("\n## Data used\n")
        w("| Item | Value |\n|---|---|")
        for lab, key in [("TESS sectors", "sectors"), ("Cadence (min)", "cadence_minutes"),
                         ("Raw points", "n_points_raw"), ("Points after cleaning", "n_points_clean"),
                         ("Transits covered", "n_transits_covered"), ("Out-of-transit scatter", "out_of_transit_scatter"),
                         ("Mid-transit time T0 (BTJD)", "t0_btjd"), ("Download/processing time (UTC)", "saved_utc")]:
            w(f"| {lab} | {m.get(key)} |")
    ep = C.RES / "energy_results.json"
    if ep.exists():
        e = load_json(ep)
        w("\n## Integrator tests (test orbit slightly eccentric)\n")
        w("| Integrator | Final energy error (dt=P/%d, %d orbits) | Final angular-momentum error | Slope of error vs dt |\n|---|---|---|---|"
          % (C.ENERGY_STEPS_PER_ORBIT, C.ENERGY_ORBITS))
        for n_ in ("Euler", "Leapfrog", "RK4"):
            w(f"| {n_} | {e['time_series'][n_]['final_energy_error']:.2e} | "
              f"{e['time_series'][n_]['final_angmom_error']:.2e} | {e['convergence'][n_]['slope']:.2f} |")
    lp = C.RES / "lightcurve_validation.json"
    if lp.exists():
        v = load_json(lp)
        w("\n## Light-curve validation\n")
        w("| Check | Value |\n|---|---|")
        w(f"| Depth, no limb darkening | {v['depth_no_limb_darkening']:.5f} (k² = {v['k_squared']:.5f}) |")
        w(f"| Depth, with limb darkening | {v['depth_with_limb_darkening']:.5f} |")
        w(f"| Duration T14: formula / simulation (h) | {v['t14_hours_formula']:.3f} / {v['t14_hours_from_simulation']:.3f} |")
        w(f"| Max difference vs analytic curve | {v['max_abs_diff_vs_analytic']:.1e} |")
        if "max_abs_diff_vs_batman" in v:
            w(f"| Max difference vs batman | {v['max_abs_diff_vs_batman']:.1e} |")
    fp = C.RES / f"fit_results_{tag}.json"
    if fp.exists():
        f = load_json(fp)
        b, s, d, a = f["best_fit"], f["sigma"], f["derived"], f["archive_values"]
        w("\n## Fit results (table T1)\n")
        w("| Parameter | Archive value | Our best fit | Difference (%) |\n|---|---|---|---|")
        w(f"| Period (days) | {a['period_days']} | fixed | |")
        w(f"| Rp/Rs | {a['k']} | {b[0]:.5f} ± {s[0]:.5f} | {pct(a['k'], b[0])} |")
        w(f"| a/Rs | {a['a_over_rs']} | {d['a_over_rs']:.3f} | {pct(a['a_over_rs'], d['a_over_rs'])} |")
        w(f"| Inclination (deg) | {a['incl_deg']} | {b[1]:.2f} ± {s[1]:.2f} | {pct(a['incl_deg'], b[1])} |")
        w(f"| Transit depth (≈ k²) | {a['k_squared']:.5f} | {d['k_squared']:.5f} | {pct(a['k_squared'], d['k_squared'])} |")
        w(f"| Transit duration T14 (h) | | {d['t14_hours']:.3f} | |")
        w(f"| Impact parameter b | | {d['b']:.3f} | |")
        w(f"| T0 shift (days) | | {b[3]:.5f} ± {s[3]:.5f} | |")
        ld = f.get("limb_darkening")
        if ld:
            w(f"| Limb darkening u1 ({'fitted' if ld['fitted'] else 'fixed'}) | {T['u1']} | {ld['u1']:.3f} | |")
            w(f"| Limb darkening u2 ({'fitted' if ld['fitted'] else 'fixed'}) | {T['u2']} | {ld['u2']:.3f} | |")
        bl = f.get("baseline")
        if bl and bl.get("fitted"):
            w(f"| Baseline offset b0 (ppm from 1) | 1 | {1e6 * (bl['b0'] - 1):+.0f} | |")
            w(f"| Baseline curvature b2 | 0 | {bl['b2']:.2e} | |")
        fw = f.get("fit_window", {})
        lab = "Reduced chi-squared (fit window)" if fw.get("half_width_hours") else "Reduced chi-squared"
        w(f"| {lab} | | {f['chi2_red']:.2f} | |")
        if fw.get("half_width_hours"):
            w(f"| Fit window (hours either side of mid-transit) | | {fw['half_width_hours']:.2f} ({fw['n_bins_used']} of {f['n_bins']} bins) | |")
            w(f"| Reduced chi-squared (all bins, same model) | | {f['chi2_red_all_bins']:.2f} | |")
        if fw.get("rms_ppm") is not None:
            w(f"| Residual rms in fit window (ppm; % of depth) | | {fw['rms_ppm']:.0f} ({fw['rms_percent_of_depth']:.2f}%) | |")
        w("\n| Model variant | Reduced chi-squared |\n|---|---|")
        for k_, v_ in f["variants_chi2_red"].items():
            w(f"| {k_} | {v_:.2f} |")
    tp = C.RES / "ttv_results.json"
    if tp.exists():
        t = load_json(tp)
        w("\n## TTV demonstration (hypothetical system)\n")
        w("| Item | Value |\n|---|---|")
        w(f"| Star mass (Msun) | {t['config']['ms']} |")
        w(f"| Planet 1: mass (Mjup), a (AU) | {t['config']['m1_mjup']}, {t['config']['a1_au']} |")
        w(f"| Planet 2: mass (Mjup), period ratio | {t['config']['m2_mjup']}, {t['config']['period_ratio']} |")
        w(f"| Transits measured | {t['n_transits']} |")
        w(f"| TTV amplitude (minutes) | {t['ttv_amplitude_minutes']:.1f} |")
        w(f"| Control run, largest shift (minutes) | {t['control_max_abs_minutes']:.5f} |")
    out = C.RES / f"part_J_tables_{tag}.md"
    out.write_text("\n".join(L), encoding="utf-8")
    print("\n".join(L))
    print("\nsaved", out)

    if args.link:
        import qrcode
        for item in args.link:
            name, url = item.split("=", 1)
            img = qrcode.make(url)
            p = C.POSTER / f"qr_{name}.png"
            img.save(p)
            print("saved", p, "->", url)


if __name__ == "__main__":
    main()
