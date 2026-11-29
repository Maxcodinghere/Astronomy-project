"""
06_make_schematics.py  ->  S1 transit schematic, S2 orbit geometry, S3 code flowchart,
                           S4 hero image (to-scale orbit + light curve)
These are explanatory diagrams. S1/S2 are drawn by us, so no citation is needed.
"""
from _common import *
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, FancyArrowPatch, Wedge
import config as C
from src.nbody import make_system, run, leapfrog, kepler_a
from src.lightcurve import transit_flux, light_curve, transit_duration
from src.plotting import setup_style, save


def s1():
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 7), gridspec_kw=dict(height_ratios=[1, 1.5]))
    xs = np.array([-2.6, -1.0, 0.0, 1.0, 2.6])
    a1.add_patch(Circle((0, 0), 1, color="#FFD43B", zorder=1))
    for i, x in enumerate(xs):
        a1.add_patch(Circle((x, 0), 0.25, color="#212529", zorder=3))
        a1.text(x, -1.45, str(i + 1), ha="center", fontsize=18, fontweight="bold")
    a1.set_xlim(-3.2, 3.2); a1.set_ylim(-1.8, 1.4); a1.set_aspect("equal"); a1.axis("off")
    a1.set_title("The planet crosses in front of the star", fontsize=20)
    xx = np.linspace(-3.2, 3.2, 600)
    ff = transit_flux(np.abs(xx), 0.25, 1.0, 0.3, 0.2)
    a2.plot(xx, ff, color=C.COL_SIM)
    xp = transit_flux(np.abs(xs), 0.25, 1.0, 0.3, 0.2)
    a2.plot(xs, xp, "o", ms=14, color="#212529")
    for i, (x, y) in enumerate(zip(xs, xp)):
        a2.text(x, y + 0.012, str(i + 1), ha="center", fontsize=16, fontweight="bold")
    a2.set_ylim(0.88, 1.04); a2.set_xlim(-3.2, 3.2)
    a2.set_xlabel("Time  →"); a2.set_ylabel("Star's brightness")
    a2.set_xticks([]); a2.set_yticks([])
    a2.annotate("Dip ≈ (Rp / Rs)²", xy=(0.15, xp[2]), xytext=(0.9, 0.915), fontsize=17,
                arrowprops=dict(arrowstyle="->", lw=1.5))
    save(fig, C.FIG / "S1_transit_schematic.png")


def s2():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 6), gridspec_kw=dict(width_ratios=[1.2, 1]))
    # side view
    inc = np.radians(78)                      # drawn tilt (illustrative)
    delta = np.pi / 2 - inc
    a1.add_patch(Circle((0, 0), 0.35, color="#FFD43B", zorder=3))
    L = 2.2
    a1.plot([-L * np.cos(delta), L * np.cos(delta)], [-L * np.sin(delta), L * np.sin(delta)], color=C.COL_SIM, lw=3)
    a1.add_patch(Circle((1.8 * np.cos(delta), 1.8 * np.sin(delta)), 0.12, color="#212529", zorder=4))
    a1.annotate("", xy=(3.4, 0), xytext=(0.5, 0), arrowprops=dict(arrowstyle="->", lw=2, color=C.COL_GREY))
    a1.text(3.45, 0.0, "to observer", va="center", fontsize=16)
    n_ = np.array([-np.sin(delta), np.cos(delta)])
    a1.annotate("", xy=n_ * 1.5, xytext=(0, 0), arrowprops=dict(arrowstyle="->", lw=2, color=C.COL_DATA))
    a1.text(n_[0] * 1.5 - 0.1, n_[1] * 1.5 + 0.1, "orbit normal", color=C.COL_DATA, fontsize=15, ha="center")
    a1.add_patch(Wedge((0, 0), 0.8, np.degrees(delta) + 90, 90 + 0.0 if False else 180 - 0.0, fill=False, alpha=0) )
    th = np.linspace(0, np.pi / 2 + delta, 40)
    a1.plot(0.9 * np.cos(th), 0.9 * np.sin(th), color=C.COL_DATA, lw=2)
    a1.text(0.55, 0.75, "i", fontsize=22, color=C.COL_DATA, fontweight="bold")
    a1.text(1.0, 0.55, "orbit (seen edge-on)", color=C.COL_SIM, fontsize=15, rotation=np.degrees(delta))
    a1.annotate("", xy=(1.8 * np.cos(delta), 1.8 * np.sin(delta)), xytext=(0, 0),
                arrowprops=dict(arrowstyle="<->", lw=1.5, color="k"))
    a1.text(0.8, 0.25, "a", fontsize=20, fontweight="bold")
    a1.set_xlim(-2.6, 4.6); a1.set_ylim(-1.5, 2.2); a1.set_aspect("equal"); a1.axis("off")
    a1.set_title("Side view", fontsize=20)
    # sky view
    a2.add_patch(Circle((0, 0), 1, color="#FFD43B"))
    b = 0.45
    a2.plot([-1.8, 1.8], [-b, -b], color=C.COL_SIM, lw=3)
    a2.add_patch(Circle((0.5, -b), 0.12, color="#212529", zorder=4))
    a2.plot([0, 0], [0, -b], color="k", lw=2)
    a2.text(0.06, -0.25, "b", fontsize=20, fontweight="bold")
    a2.annotate("", xy=(1, 0.0), xytext=(0, 0.0), arrowprops=dict(arrowstyle="<->", lw=1.5))
    a2.text(0.45, 0.07, "Rs", fontsize=18, fontweight="bold")
    a2.text(0.5, -b - 0.3, "Rp", fontsize=16, ha="center", fontweight="bold")
    a2.text(-1.8, -b + 0.08, "planet's path", color=C.COL_SIM, fontsize=15)
    a2.set_xlim(-1.9, 1.9); a2.set_ylim(-1.5, 1.4); a2.set_aspect("equal"); a2.axis("off")
    a2.set_title("As the observer sees it", fontsize=20)
    save(fig, C.FIG / "S2_orbit_geometry.png")


def s3():
    fig, ax = plt.subplots(figsize=(14, 7.5))
    ax.set_xlim(0, 14); ax.set_ylim(0, 7.5); ax.axis("off")
    boxes = [
        (0.4, 5.0, "1  Inputs", "star & planet masses,\nradii, orbital period"),
        (3.8, 5.0, "2  Kepler's law", "a³ = M P²\n→ orbit size a"),
        (7.2, 5.0, "3  N-body gravity", "Newton's law, leapfrog\n(Euler, RK4 for tests)"),
        (10.6, 5.0, "4  Orbits", "position of every body\nat every time step"),
        (10.6, 1.6, "5  Light curve", "blocked light +\nlimb darkening"),
        (7.2, 1.6, "6  TESS data", "download, clean,\nfold, bin"),
        (3.8, 1.6, "7  Fit", "least squares:\nRp/Rs, i, Rs, T0"),
        (0.4, 1.6, "8  Results", "depth, duration, χ²,\nenergy tests, TTV"),
    ]
    cols = [C.COL_GREY, C.COL_GREY, C.COL_SIM, C.COL_SIM, C.COL_SIM, C.COL_DATA, C.COL_DATA, C.COL_REF]
    for (x, y, h, t), c in zip(boxes, cols):
        ax.add_patch(FancyBboxPatch((x, y), 3.0, 1.9, boxstyle="round,pad=0.05,rounding_size=0.15",
                                    fc="white", ec=c, lw=3))
        ax.text(x + 1.5, y + 1.45, h, ha="center", va="center", fontsize=16, fontweight="bold", color=c)
        ax.text(x + 1.5, y + 0.62, t, ha="center", va="center", fontsize=14)
    arr = dict(arrowstyle="-|>", lw=2.5, color="#343A40", mutation_scale=22)
    for x in (3.45, 6.85, 10.25):
        ax.add_patch(FancyArrowPatch((x, 5.95), (x + 0.4, 5.95), **arr))
    ax.add_patch(FancyArrowPatch((12.1, 4.95), (12.1, 3.55), **arr))
    for x in (10.25, 6.85, 3.45):
        ax.add_patch(FancyArrowPatch((x, 2.55), (x - 0.4, 2.55), **arr))
    save(fig, C.FIG / "S3_code_flowchart.png")


def s4():
    T = C.get_target(None)
    P_yr = T["period_days"] / C.DAY_PER_YEAR
    mp = T["mp_mjup"] * C.MJUP_MSUN
    a = kepler_a(T["ms_msun"] + mp, P_yr)
    rs, rp = T["rs_rsun"] * C.RSUN_AU, T["rp_rjup"] * C.RJUP_AU
    steps = 1000
    m, pos, vel = make_system(T["ms_msun"], [dict(m=mp, a=a, phase=-0.18)], 90.0)
    r = run(leapfrog, m, pos, vel, P_yr / steps, steps, energy_every=10 ** 9)
    fl = light_curve(r["pos"], rs, T["k"] * rs, T["u1"], T["u2"])
    P = T["period_days"]
    tp = r["t"] * C.DAY_PER_YEAR
    j = int(np.argmin(np.abs(tp - 0.18 / (2 * np.pi) * P)))        # a moment just before mid-transit
    i_mid = int(np.argmin(np.where(r["pos"][:, 1, 0] > 0, np.abs(r["pos"][:, 1, 1] - r["pos"][:, 0, 1]), 9)))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 6), gridspec_kw=dict(width_ratios=[1, 1.25]))
    th = np.linspace(0, 2 * np.pi, 300)
    a1.plot(a * np.cos(th), a * np.sin(th), "--", color=C.COL_GREY, lw=1.5)
    ps = r["pos"][j]
    a1.add_patch(Circle(ps[0, :2], rs, color="#FFD43B", zorder=3))
    a1.add_patch(Circle(ps[1, :2], rp, color="#212529", zorder=4))
    a1.annotate("", xy=(1.5 * a, 0), xytext=(1.15 * a, 0), arrowprops=dict(arrowstyle="->", lw=3, color=C.COL_DATA))
    a1.text(1.5 * a, 0.12 * a, "to us", color=C.COL_DATA, fontsize=18, ha="right")
    a1.set_xlim(-1.4 * a, 1.6 * a); a1.set_ylim(-1.4 * a, 1.4 * a); a1.set_aspect("equal"); a1.axis("off")
    a1.set_title(f"{T['planet']} orbit (to scale)", fontsize=20)
    td = (tp - tp[i_mid] + P / 2) % P - P / 2
    o = np.argsort(td)
    a2.plot(td[o] * 24, fl[o], color=C.COL_SIM)
    a2.plot(td[j] * 24 if False else ((tp[j] - tp[i_mid] + P / 2) % P - P / 2) * 24, fl[j], "o", ms=14, color="#212529")
    a2.set_xlabel("Time from mid-transit (hours)"); a2.set_ylabel("Relative flux")
    a2.set_title("Simulated light curve", fontsize=20)
    a2.set_xlim(-6, 6)
    fig.subplots_adjust(wspace=0.35)
    save(fig, C.FIG / "S4_hero_orbit_and_lightcurve.png")


if __name__ == "__main__":
    parse_args("Make explanatory diagrams")
    setup_style()
    s1(); s2(); s3(); s4()
