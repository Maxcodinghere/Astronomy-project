"""
05_ttv_demo.py  ->  figure M1 and results/ttv_results.json

HYPOTHETICAL two-planet system (see config.TTV): a second planet near a 2:1
period ratio tugs on the inner planet, so its transits are not perfectly on schedule.
We measure every mid-transit time, fit a straight line (constant period), and plot
what is left over: observed minus calculated (O-C), in minutes.
Control run: same system with the second planet's mass set to zero.
Label this clearly as a made-up system on the poster.
"""
from _common import *
import numpy as np
import matplotlib.pyplot as plt
import config as C
from src.ttv import simulate_ttv, observed_minus_calculated
from src.plotting import setup_style, save


def main():
    parse_args("Transit timing variation demonstration")
    cfg = C.TTV
    setup_style()
    tt, P1, a2, res = simulate_ttv(cfg)
    n, oc, P_fit = observed_minus_calculated(tt)
    tt0, _, _, _ = simulate_ttv(cfg, m2_mjup=0.0)
    n0, oc0, _ = observed_minus_calculated(tt0)
    E = res["E"]
    out = dict(config=cfg, inner_period_days_nominal=P1, inner_period_days_fitted=P_fit,
               outer_semi_major_axis_au=a2, n_transits=len(tt),
               ttv_amplitude_minutes=float((oc.max() - oc.min()) / 2),
               control_max_abs_minutes=float(np.abs(oc0).max()),
               energy_error_of_run=float(abs(E[-1] / E[0] - 1)))
    print(f"{len(tt)} transits; TTV amplitude = {out['ttv_amplitude_minutes']:.1f} min; "
          f"control = {out['control_max_abs_minutes']:.4f} min")
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(n0, oc0, "o-", ms=5, lw=1.5, color=C.COL_GREY, label="Control: no second planet")
    ax.plot(n, oc, "o-", ms=5, lw=2, color=C.COL_SIM,
            label=f"With second planet ({cfg['m2_mjup']:g} Mjup, period ratio {cfg['period_ratio']:g})")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xlabel("Transit number"); ax.set_ylabel("Observed − calculated (minutes)")
    ax.legend(frameon=False, fontsize=14, loc="upper right")
    ax.set_title("Hypothetical system")
    save(fig, C.FIG / "M1_ttv.png")
    save_json(C.RES / "ttv_results.json", out)


if __name__ == "__main__":
    main()
