"""
01_energy_tests.py  ->  figures E1, E2 and results/energy_results.json

E1: relative energy error vs time for Euler, Leapfrog, RK4 (log axis).
E2: worst energy error vs step size dt (log-log); slopes should be about
    1 (Euler), 2 (Leapfrog), 4 (RK4).
Also checks angular momentum conservation.
The test orbit is slightly eccentric (speed = TEST_VFAC x circular speed), because a
perfectly circular orbit hides most integrator errors. dt is quoted as a fraction of
the circular period P.
"""
from _common import *
import numpy as np
import matplotlib.pyplot as plt
import config as C
from src.nbody import METHODS, make_system, run, kepler_a
from src.plotting import setup_style, save

STYLE = {"Euler": ("#C92A2A", "-"), "Leapfrog": (C.COL_SIM, "-"), "RK4": (C.COL_DATA, "-")}


def system(target):
    P_yr = target["period_days"] / C.DAY_PER_YEAR
    mp = target["mp_mjup"] * C.MJUP_MSUN
    a = kepler_a(target["ms_msun"] + mp, P_yr)
    return P_yr, make_system(target["ms_msun"], [dict(m=mp, a=a, vfac=C.TEST_VFAC)], 90.0)


def rel_err(arr):
    return np.abs(arr / arr[0] - 1)


def main():
    args = parse_args("Energy conservation tests")
    target = C.get_target(args.target)
    setup_style()
    P, (m, pos, vel) = system(target)
    out = {"target": target["planet"], "period_days": target["period_days"], "time_series": {}, "convergence": {}}

    # ---- E1: error vs time ----
    n = C.ENERGY_ORBITS * C.ENERGY_STEPS_PER_ORBIT
    dt = P / C.ENERGY_STEPS_PER_ORBIT
    fig, ax = plt.subplots(figsize=(9, 6))
    for name, f in METHODS.items():
        r = run(f, m, pos, vel, dt, n, store_every=n + 1, energy_every=C.ENERGY_STEPS_PER_ORBIT // 5)
        eE, eL = rel_err(r["E"]), rel_err(r["L"])
        eE[0] = np.nan
        ax.semilogy(r["tE"] / P, np.maximum(eE, 1e-17), label=name, color=STYLE[name][0])
        out["time_series"][name] = dict(final_energy_error=float(eE[-1]), max_energy_error=float(np.nanmax(eE)),
                                        final_angmom_error=float(eL[-1]))
        print(f"{name:9s} final dE/E = {eE[-1]:.2e}   final dL/L = {eL[-1]:.2e}")
    ax.set_xlabel("Time (orbits)")
    ax.set_ylabel("Relative energy error |ΔE/E₀|")
    ax.set_title(f"Energy error, dt = P/{C.ENERGY_STEPS_PER_ORBIT}")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25, which="both")
    save(fig, C.FIG / "E1_energy_error_vs_time.png")

    # ---- E2: error vs step size ----
    fig, ax = plt.subplots(figsize=(9, 6))
    for name, f in METHODS.items():
        dts, errs = [], []
        for spo in C.CONVERGENCE_STEPS:
            nn = C.CONVERGENCE_ORBITS * spo
            r = run(f, m, pos, vel, P / spo, nn, store_every=nn + 1, energy_every=max(spo // 10, 1))
            dts.append(1.0 / spo)
            errs.append(max(np.nanmax(rel_err(r["E"])[1:]), 1e-17))
        slope = float(np.polyfit(np.log10(dts), np.log10(errs), 1)[0])
        ax.loglog(dts, errs, "o-", ms=9, label=f"{name} (slope {slope:.1f})", color=STYLE[name][0])
        out["convergence"][name] = dict(dt_over_P=dts, max_energy_error=errs, slope=slope)
        print(f"{name:9s} slope of error vs dt = {slope:.2f}")
    ax.set_xlabel("Step size dt / P")
    ax.set_ylabel("Worst relative energy error")
    ax.set_title(f"Accuracy vs step size ({C.CONVERGENCE_ORBITS} orbits)")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25, which="both")
    save(fig, C.FIG / "E2_error_vs_dt.png")
    save_json(C.RES / "energy_results.json", out)


if __name__ == "__main__":
    main()
