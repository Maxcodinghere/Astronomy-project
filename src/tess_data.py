"""
tess_data.py  -  get TESS data, clean it, fold it, bin it.

Real data:       download_tess()   (needs internet + lightkurve)
Practice data:   make_synthetic()  (a FAKE light curve to test the pipeline;
                                    never show it on the poster as real data)
"""
import json
import datetime
import numpy as np
from .lightcurve import analytic_curve, transit_duration


# --------------------------------------------------------------- download ----
def download_tess(search_name, exptime=120):
    """Download and stitch all 2-minute SPOC light curves of a star.
    Returns time (BTJD days), flux (normalised), flux_err, and a list of sectors."""
    import lightkurve as lk
    sr = lk.search_lightcurve(search_name, mission="TESS", author="SPOC", exptime=exptime)
    if len(sr) == 0:
        raise RuntimeError(f"No TESS 2-minute SPOC light curves found for {search_name}. "
                           "Try another target or remove the exptime filter.")
    print(sr)
    sectors = [int(s) for s in sr.table["sequence_number"]] if "sequence_number" in sr.table.colnames else []
    lc = sr.download_all().stitch().remove_nans()
    return (np.asarray(lc.time.value, float), np.asarray(lc.flux.value, float),
            np.asarray(lc.flux_err.value, float), sectors)


# -------------------------------------------------------------- synthetic ----
def make_synthetic(target, n_days=27.0, cadence_min=2.0, noise_ppm=500.0, seed=1):
    """FAKE TESS-like data: analytic transits + slow drift + white noise."""
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, n_days, cadence_min / 1440.0) + 1000.0
    P = target["period_days"]
    t0_true = 1000.0 + 0.3 * P
    f = analytic_curve(t, P, target["a_over_rs"], target["incl_deg"], target["k"],
                       target["u1"], target["u2"], t0=t0_true)
    drift = 1 + 0.002 * np.sin(2 * np.pi * (t - t[0]) / 7.3) + 0.0005 * (t - t[0]) / n_days
    err = np.full(len(t), noise_ppm * 1e-6)
    return t, f * drift + rng.normal(0, err), err, t0_true


# ---------------------------------------------------------------- cleaning ----
def find_epoch(t, f, period, nbins=200):
    """Rough mid-transit time: fold on the period, find the darkest bin."""
    ph = ((t - t.min()) % period) / period
    idx = np.minimum((ph * nbins).astype(int), nbins - 1)
    med = np.array([np.median(f[idx == i]) if np.any(idx == i) else np.inf for i in range(nbins)])
    return t.min() + (np.argmin(med) + 0.5) / nbins * period


def clean_lightcurve(t, f, e, target, window=901):
    """Remove slow drifts WITHOUT erasing the transit: mask the transits first,
    then flatten. Returns time, flux, err of the flattened light curve and T0."""
    import lightkurve as lk
    P = target["period_days"]
    dur = transit_duration(P, target["k"], target["a_over_rs"], target["incl_deg"])
    t0 = find_epoch(t, f / np.median(f), P)
    lc = lk.LightCurve(time=t, flux=f, flux_err=e)
    mask = lc.create_transit_mask(period=P, transit_time=t0, duration=1.5 * dur)
    flat = lc.flatten(window_length=window, mask=mask)
    flat = flat.remove_outliers(sigma_upper=4, sigma_lower=20)   # keep the dips
    return (np.asarray(flat.time.value, float), np.asarray(flat.flux.value, float),
            np.asarray(flat.flux_err.value, float), float(t0))


# ----------------------------------------------------------- fold and bin ----
def fold(t, period, t0):
    """Phase in days, from -P/2 to +P/2, with the transit at 0."""
    return ((t - t0 + period / 2) % period) - period / 2


def bin_curve(phase, flux, period, bin_minutes=5.0):
    """Average into equal-width phase bins. Returns centre, mean, standard error, count."""
    bw = bin_minutes / 1440.0
    edges = np.arange(-period / 2, period / 2 + bw, bw)
    idx = np.digitize(phase, edges) - 1
    c, m, s, n = [], [], [], []
    for i in range(len(edges) - 1):
        sel = idx == i
        if sel.sum() >= 3:
            c.append(0.5 * (edges[i] + edges[i + 1]))
            m.append(flux[sel].mean())
            s.append(max(flux[sel].std(ddof=1) / np.sqrt(sel.sum()), 1e-6))
            n.append(int(sel.sum()))
    return np.array(c), np.array(m), np.array(s), np.array(n)


# --------------------------------------------------------------- file i/o ----
def save_csv(path, t, f, e):
    np.savetxt(path, np.column_stack([t, f, e]), delimiter=",",
               header="time_btjd,flux,flux_err", comments="")


def load_csv(path):
    d = np.genfromtxt(path, delimiter=",", names=True)
    return d["time_btjd"], d["flux"], d["flux_err"]


def save_meta(path, **kw):
    kw["saved_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    with open(path, "w", encoding='utf-8') as fh:
        json.dump(kw, fh, indent=2)
