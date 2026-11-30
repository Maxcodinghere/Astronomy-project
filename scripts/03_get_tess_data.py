"""
03_get_tess_data.py  ->  data/raw, data/processed, figures D1, D2, D3

Real data:       python 03_get_tess_data.py
Practice data:   python 03_get_tess_data.py --synthetic     (FAKE data, files are
                 named *_SYNTHETIC so they can never be mixed up with real data)

D1 raw light curve, D2 flattened light curve, D3 folded + binned light curve.
"""
from _common import *
import numpy as np
import matplotlib.pyplot as plt
import config as C
from src.tess_data import (download_tess, make_synthetic, clean_lightcurve, fold, bin_curve,
                           save_csv, save_meta)
from src.lightcurve import transit_duration
from src.plotting import setup_style, save


def main():
    args = parse_args("Get, clean, fold and bin the light curve", synthetic=True)
    T = C.get_target(args.target)
    tag = T["key"] + ("_SYNTHETIC" if args.synthetic else "")
    P = T["period_days"]
    setup_style()

    if args.synthetic:
        print("*** SYNTHETIC (fake) data: pipeline test only ***")
        t, f, e, _ = make_synthetic(T)
        sectors = []
    else:
        t, f, e, sectors = download_tess(T["search_name"])
    med = np.median(f)
    f, e = f / med, e / med
    save_csv(C.DATA_RAW / f"{tag}_raw.csv", t, f, e)

    tf, ff, ef, t0 = clean_lightcurve(t, f, e, T, window=C.FLATTEN_WINDOW)
    save_csv(C.DATA_PROC / f"{tag}_flat.csv", tf, ff, ef)

    ph = fold(tf, P, t0)
    pc, pm, ps, pn = bin_curve(ph, ff, P, C.BIN_MINUTES)
    out_noise = float(np.std(ff[np.abs(ph) > 0.15 * P]))
    # count the transits that really have data (>= 20 in-transit points), not the time span
    dur = transit_duration(P, T["k"], T["a_over_rs"], T["incl_deg"])
    epoch = np.floor((tf - t0 + P / 2) / P).astype(int)
    _, cnt = np.unique(epoch[np.abs(ph) < dur / 2], return_counts=True)
    n_transits = int(np.sum(cnt >= 20))
    save_meta(C.DATA_PROC / f"{tag}_meta.json", target=T["planet"], key=T["key"], synthetic=bool(args.synthetic),
              sectors=sectors, n_points_raw=int(len(t)), n_points_clean=int(len(tf)),
              cadence_minutes=float(np.median(np.diff(t)) * 1440), period_days=P, t0_btjd=t0,
              n_transits_covered=n_transits, out_of_transit_scatter=out_noise,
              bin_minutes=C.BIN_MINUTES, flatten_window=C.FLATTEN_WINDOW)
    print(f"{len(t)} raw points, {len(tf)} after cleaning, scatter {out_noise*1e6:.0f} ppm, T0 = {t0:.5f} BTJD")

    title = "SYNTHETIC (fake) data" if args.synthetic else f"TESS: {T['planet']}"
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.plot(t, f, ".", ms=1.5, color=C.COL_DATA)
    ax.set_xlabel("Time (BTJD, days)"); ax.set_ylabel("Normalised flux"); ax.set_title(title + " - raw")
    save(fig, C.FIG / f"D1_raw_{tag}.png")
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.plot(tf, ff, ".", ms=1.5, color=C.COL_DATA)
    ax.set_xlabel("Time (BTJD, days)"); ax.set_ylabel("Normalised flux"); ax.set_title(title + " - flattened")
    save(fig, C.FIG / f"D2_flattened_{tag}.png")
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(ph * 24, ff, ".", ms=1.5, color=C.COL_GREY, alpha=0.35, label="All points")
    ax.errorbar(pc * 24, pm, ps, fmt="o", ms=5, color=C.COL_DATA, label=f"{C.BIN_MINUTES:.0f}-min bins")
    ax.set_xlabel("Time from mid-transit (hours)"); ax.set_ylabel("Normalised flux")
    ax.set_title(title + " - folded"); ax.legend(frameon=False, loc="lower right")
    save(fig, C.FIG / f"D3_folded_{tag}.png")


if __name__ == "__main__":
    main()
