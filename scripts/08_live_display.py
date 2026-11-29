"""
08_live_display.py  -  the interactive simulation to show next to the poster.

  python 08_live_display.py                 opens the window (animated orbit + growing light curve)
  python 08_live_display.py --save-frame    saves poster/live_display_frame.png and exits (no window)

Sliders: planet mass, planet size (Rp/Rs), inclination. The orbit is re-simulated
with the leapfrog N-body code each time you move a slider.
Close the window to quit. Test it on the exact laptop you will use.
"""
from _common import *
import sys
import numpy as np
import config as C

SAVE = "--save-frame" in sys.argv
import matplotlib
if SAVE:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.patches import Circle
from matplotlib.widgets import Slider
from src.nbody import make_system, run, leapfrog, kepler_a
from src.lightcurve import light_curve

T = C.get_target(None)
P_yr = T["period_days"] / C.DAY_PER_YEAR
RS = T["rs_rsun"] * C.RSUN_AU
STEPS = 600


def simulate(mp_mjup, k, incl):
    mp = mp_mjup * C.MJUP_MSUN
    a = kepler_a(T["ms_msun"] + mp, P_yr)
    m, pos, vel = make_system(T["ms_msun"], [dict(m=mp, a=a, phase=-0.9)], incl)
    r = run(leapfrog, m, pos, vel, P_yr / STEPS, STEPS, energy_every=10 ** 9)
    fl = light_curve(r["pos"], RS, k * RS, T["u1"], T["u2"])
    return r["pos"], fl, a


state = {}
fig = plt.figure(figsize=(12, 7.5))
ax_o = fig.add_axes([0.04, 0.38, 0.38, 0.55])
ax_l = fig.add_axes([0.52, 0.42, 0.44, 0.5])
ax_o.set_aspect("equal"); ax_o.axis("off")
ax_l.set_xlabel("Time (fraction of one orbit)"); ax_l.set_ylabel("Relative flux")
star = Circle((0, 0), RS, color="#FFD43B", zorder=3); ax_o.add_patch(star)
planet = Circle((0, 0), 0.1 * RS, color="#212529", zorder=4); ax_o.add_patch(planet)
orbit_line, = ax_o.plot([], [], "--", color=C.COL_GREY, lw=1)
lc_line, = ax_l.plot([], [], color=C.COL_SIM, lw=2.5)
dot, = ax_l.plot([], [], "o", ms=11, color="#212529")
ax_o.set_title(f"{T['planet']} (simulation; top-down view)")

s_m = Slider(fig.add_axes([0.2, 0.22, 0.6, 0.03]), "Planet mass (Mjup)", 0.1, 15, valinit=T["mp_mjup"])
s_k = Slider(fig.add_axes([0.2, 0.15, 0.6, 0.03]), "Rp / Rs", 0.03, 0.25, valinit=T["k"])
s_i = Slider(fig.add_axes([0.2, 0.08, 0.6, 0.03]), "Inclination (deg)", 80, 90, valinit=min(T["incl_deg"], 90))


def rebuild(_=None):
    pos, fl, a = simulate(s_m.val, s_k.val, s_i.val)
    state.update(pos=pos, fl=fl, a=a)
    lim = 1.4 * a
    ax_o.set_xlim(-lim, lim); ax_o.set_ylim(-lim, lim)
    planet.set_radius(s_k.val * RS)
    orbit_line.set_data(pos[:, 1, 0], pos[:, 1, 1])
    ax_l.set_xlim(0, 1)
    ax_l.set_ylim(min(fl.min(), 1 - 1e-4) - 0.002, 1.003)
    lc_line.set_data([], [])


def frame(i):
    i = i % STEPS
    pos, fl = state["pos"], state["fl"]
    star.center = tuple(pos[i, 0, :2]); planet.center = tuple(pos[i, 1, :2])
    x = np.arange(i + 1) / STEPS
    lc_line.set_data(x, fl[: i + 1]); dot.set_data([x[-1]], [fl[i]])
    return star, planet, lc_line, dot


rebuild()
for s in (s_m, s_k, s_i):
    s.on_changed(rebuild)

if SAVE:
    frame(int(0.5 * STEPS) - 6)
    fig.savefig(C.POSTER / "live_display_frame.png", dpi=150)
    print("saved", C.POSTER / "live_display_frame.png")
else:
    anim = FuncAnimation(fig, frame, frames=STEPS, interval=20, blit=False)
    plt.show()
