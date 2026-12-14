"""Fit one night's re-measured centroids with a short-arc 2-body model seen from CTIO, and plot the position
residuals against time: (a) about a straight line through the 4 per-quarter measurements and (b) about
the 2-body fit. Optionally overlay a truth ephemeris and compare distances. See README.md for the method.

- **Coordinates.** Gnomonic offsets (arcsec) about the track's mean direction, so a great circle is
  straight. (Plain RA·cos(Dec0) offsets bend a fast track by up to ~0.1".)
- **Per-quarter measurements** (PR #52's reporting scheme B). Each quarter's centroids are fitted with a
  weighted line, evaluated at the mid-time of the quarter's middle exposure, with that fit's error.
- **2-body fit** (shortarc.py). Solar gravity, CTIO's barycentric position (Earth's rotation and orbit), and
  exact projection; 6 parameters including the distance D from the observer and its rate. The
  distance error is scaled by sqrt(chi2/dof) when that exceeds 1 (a systematic floor at high SNR).
- **Outliers.** Exposures more than 5x the robust (MAD) scatter of the normalized residuals about the 2-body
  fit are dropped one at a time, and listed.
- **Truth** (--truth, from fetch_truth.py). The ephemeris track is drawn after removing its best-fit offset and
  rate relative to the data, since only its curvature is compared. Its distance is either the file's delta
  column (--truth-distance column) or the distance the noise-free ephemeris track itself implies under the
  same 2-body fit (--truth-distance fit).

Usage:  python plot_line_deviation.py <remeasured.csv> [--truth truth.csv] [--truth-distance column|fit]
                                      [--title TEXT] [--out out.png]"""
import argparse
import csv
import os
import sys

import astropy.units as u
import matplotlib
import numpy as np
from astropy.coordinates import Longitude
from astropy.time import Time
from scipy.stats import chi2 as chi2_dist

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shortarc import CTIO, ShortArc, unit  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CLIP = 5.0
C = {"four": "#f47230", "sa": "#257de0", "truth": "#00b894", "data": "#9c9c9c", "text": "#3a3a3a"}

ap = argparse.ArgumentParser()
ap.add_argument("csv")
ap.add_argument("--truth")
ap.add_argument("--truth-distance", choices=["column", "fit"], default="column")
ap.add_argument("--title")
ap.add_argument("--out")
args = ap.parse_args()
out = args.out or args.csv.replace(".csv", "_line_deviation.png")
title = args.title or os.path.basename(args.csv).replace(".csv", "")

rows = [r for r in csv.DictReader(open(args.csv)) if r["found"] == "1" and r["centroid_flag"] == "0"]
rows.sort(key=lambda r: float(r["mjd_tai"]))
n_found = len(rows)
clipped = []
while True:  # drop the worst exposure while any is > CLIP x the robust scatter about the 2-body fit
    f = lambda k: np.array([float(r[k]) for r in rows])  # noqa: E731
    times = Time(f("mjd_tai"), format="mjd", scale="tai")
    ra, dec = f("centroid_ra_deg"), f("centroid_dec_deg")
    sra, sdec = f("centroid_ra_cosdec_err_arcsec"), f("centroid_dec_err_arcsec")
    n = len(rows)
    sa = ShortArc(times, ra, dec, sra, sdec)
    z = sa.resid(sa.fit()[0])
    zz = np.maximum(np.abs(z[:n]), np.abs(z[n:])) / (1.4826 * np.median(np.abs(z)))
    if zz.max() <= CLIP:
        break
    worst = int(np.argmax(zz))
    clipped.append((round(float(times.mjd[worst]), 5), round(float(zz[worst]), 1)))
    rows.pop(worst)
h = (times.mjd - times.mjd[0]) * 24  # hours since the first exposure
segs = np.array_split(np.arange(n), 4)

Y = {"ra": sa.obs[:n], "dec": sa.obs[n:]}
S = {"ra": sra, "dec": sdec}

lst = times.sidereal_time("apparent", longitude=CTIO.lon)
ha = Longitude(lst - Longitude(np.degrees(sa.ra_c) * u.deg), wrap_angle=180 * u.deg).hour
h_transit = np.interp(0.0, ha, h) if ha.min() < 0 < ha.max() else None


def wlsq(A, y, s):
    W = 1 / s ** 2
    cov = np.linalg.inv(A.T @ (A * W[:, None]))
    return cov @ (A.T @ (W * y)), cov


def line(x):
    return np.column_stack([np.ones_like(x), x])


# ---- straight lines and the 4 per-quarter measurements ----
models = {"line": {}, "four": {}, "quad": {}}
quarters = {}
for k in Y:
    y, s = Y[k], S[k]
    models["line"][k] = line(h) @ wlsq(line(h), y, s)[0]
    tq, yq, eq = [], [], []
    for i in segs:  # each quarter reported at its middle exposure's real mid-time
        tm = h[i][len(i) // 2]
        pq, cq = wlsq(line(h[i] - tm), y[i], s[i])
        tq.append(tm)
        yq.append(pq[0])
        eq.append(np.sqrt(cq[0, 0]))
    tq, yq, eq = map(np.array, (tq, yq, eq))
    quarters[k] = (tq, yq, eq)
    models["four"][k] = line(h) @ wlsq(line(tq), yq, eq)[0]
    A = np.column_stack([np.ones_like(h), h, h ** 2])
    models["quad"][k] = A @ wlsq(A, y, s)[0]

# ---- 2-body fits: the physical model, and two alternatives for comparison ----
p, cov = sa.fit()
scale = max(1.0, np.sqrt(sa.chi2 / sa.dof))  # inflate for a systematic floor when chi2/dof > 1
D, sD_formal = p[2], np.sqrt(cov[2, 2])
sD = sD_formal * scale
m = sa.model(p)
models["sa"] = {"ra": m[:n], "dec": m[n:]}
rot = ShortArc(times, ra, dec, sra, sdec, observer="rotation")  # the earlier line + diurnal parallax model
prot, crot = rot.fit()
geo = ShortArc(times, ra, dec, sra, sdec, observer="geocentric")  # no diurnal parallax at all
geo.fit()

# ---- truth ephemeris ----
truth = None
if args.truth:
    tr = np.loadtxt(args.truth, delimiter=",", skiprows=1)
    tr = tr[[int(np.argmin(np.abs(tr[:, 0] - mj))) for mj in times.utc.mjd]]
    assert np.max(np.abs(tr[:, 0] - times.utc.mjd)) * 86400 < 0.01, "truth times don't match the exposures"
    tsa = ShortArc(times, tr[:, 2], tr[:, 3])
    ptr, _ = tsa.fit()
    tobs = sa.project(unit(np.radians(tr[:, 2]), np.radians(tr[:, 3])))
    T = {}
    for j, k in enumerate(("ra", "dec")):
        tk = tobs[j * n:(j + 1) * n]
        T[k] = tk + line(h) @ wlsq(line(h), Y[k] - tk, S[k])[0]  # align offset and rate to the data
    D_col = float(np.interp(sa.t0, times.utc.mjd, tr[:, 1]))
    truth = dict(T=T, D_col=D_col, D_fit=ptr[2], rms_mas=tsa.resid(ptr).std() * 1e3,
                 D_true=D_col if args.truth_distance == "column" else ptr[2])

chi2 = {mm: {k: float(np.sum(((Y[k] - models[mm][k]) / S[k]) ** 2)) for k in Y} for mm in models}
npar = {"line": 2, "four": 2, "quad": 3, "sa": 3}  # 2-body: 6 parameters over 2 axes
dof = {mm: n - npar[mm] for mm in models}

print(f"{n} centroids over {h[-1]:.2f} h; transit at {None if h_transit is None else round(h_transit, 2)} h "
      f"(hour angle {ha[0]:+.2f} to {ha[-1]:+.2f} h); median SNR {np.median(f('snr')):.1f}")
for mm in models:
    print(f"  {mm:5s} chi2/dof  east {chi2[mm]['ra'] / dof[mm]:.3f}   north {chi2[mm]['dec'] / dof[mm]:.3f}"
          f"   (chi2 {chi2[mm]['ra']:.1f}, {chi2[mm]['dec']:.1f})")
print(f"  median errors east {np.median(sra):.4f}\", north {np.median(sdec):.4f}\"; kept {n} of {n_found} unflagged "
      f"centroids; clipped (MJD TAI, robust sigmas): {clipped}")
print(f"  2-body (topocentric): D = {D:.4f} +- {sD_formal:.4f} (formal) +- {sD:.4f} (x {scale:.2f}) AU   dD/dt = {p[5]:+.5f} AU/day   chi2 {sa.chi2:.1f}/{sa.dof}")
print(f"  distance held at 100 AU (no parallax; other 5 parameters refitted): delta chi2 "
      f"{sa.chi2_at(100.0) - sa.chi2:+.1f}")
print(f"  2-body, geocentric observer, distance free (no diurnal parallax): D = {geo.p[2]:.4f} AU, chi2 {geo.chi2:.1f} "
      f"(delta chi2 vs topocentric {geo.chi2 - sa.chi2:+.1f}; can fall into a spurious near solution)")
print(f"  rotation-only line + parallax (earlier model): D = {prot[2]:.4f} +- {np.sqrt(crot[2, 2]):.4f} AU")
for k in Y:
    dev = models["sa"][k] - models["line"][k]
    print(f"  {k}: 2-body model's deviation from the single line: {dev.min():+.3f} to {dev.max():+.3f} arcsec")
if truth:
    print(f"  truth: delta column {truth['D_col']:.4f} AU; noise-free 2-body fit of the truth track D = "
          f"{truth['D_fit']:.4f} AU (rms {truth['rms_mas']:.3f} mas); using {truth['D_true']:.4f} AU")
    print(f"  fitted - truth = {D - truth['D_true']:+.4f} AU = {(D - truth['D_true']) / sD:+.2f} sigma "
          f"({(D / truth['D_true'] - 1) * 100:+.1f}%)")
    for k in Y:
        r = Y[k] - truth["T"][k]
        print(f"  {k}: data about the aligned truth track: chi2 {np.sum((r / S[k]) ** 2):.1f} for {n - 2} dof")

# ---- figure: 2 rows (reference model) x 2 columns (axes) ----
fig, axes = plt.subplots(2, 2, figsize=(12, 7.4), sharex=True, sharey=True, constrained_layout=True)
names = {"ra": "east (ξ) residual", "dec": "north (η) residual"}
dlab = f"D = {D:.3f} ± {sD:.3f} AU" + (f" (error ×{scale:.1f} for χ²/dof)" if scale > 1.05 else "")
rowdef = [("four", "about a straight line fitted to the 4 reported measurements"),
          ("sa", f"about the 2-body fit from CTIO, {dlab}")]
lim = 1.15 * max(np.percentile(np.abs(Y[k] - models["four"][k]) + S[k], 98) for k in Y)
joint_q = 0.0
for col, k in enumerate(("ra", "dec")):
    tq, yq, eq = quarters[k]
    for row, (mm, label) in enumerate(rowdef):
        ax = axes[row, col]
        ref = models[mm][k]
        ax.errorbar(h, Y[k] - ref, yerr=S[k], fmt="o", ms=3, color=C["data"], ecolor=C["data"], elinewidth=0.6,
                    alpha=0.4, zorder=1, label="per-exposure centroid ±1σ")
        model_q = np.interp(tq, h, ref)
        ax.errorbar(tq, yq - model_q, yerr=eq, fmt="s", ms=7, color=C["text"], ecolor=C["text"], elinewidth=1.6,
                    capsize=3, zorder=5, label="the 4 reported measurements (one per quarter) ±1σ")
        ax.axhline(0, color=C[mm], lw=2, zorder=2,
                   label="straight line through the 4 measurements (zero line, top row)" if mm == "four" else None)
        if mm == "four":
            ax.plot(h, models["sa"][k] - ref, color=C["sa"], lw=2, zorder=3,
                    label=f"2-body fit from CTIO, {dlab} (zero line, bottom row)")
        if truth:
            ax.plot(h, truth["T"][k] - ref, color=C["truth"], lw=1.6, ls=(0, (5, 2)), zorder=4,
                    label=f"truth ephemeris, offset and rate aligned to the data (D = {truth['D_true']:.3f} AU)")
        for b in segs[1:]:
            ax.axvline(h[b[0]] - 0.5 * (h[b[0]] - h[b[0] - 1]), color="#8a8a8a", lw=1.0, ls=(0, (6, 3)), zorder=0)
        if h_transit is not None:
            ax.axvline(h_transit, color=C["text"], lw=0.8, ls=":", zorder=0)
        chi2_q = float(np.sum(((yq - model_q) / eq) ** 2))
        if mm == "sa":
            joint_q += chi2_q
        print(f"  {k}: 4 measurements about {mm}: chi2 {chi2_q:.2f}; offsets (mas) {np.round((yq - model_q) * 1e3, 1)}, "
              f"errors (mas) {np.round(eq * 1e3, 1)}")
        ax.text(0.01, 0.97, f"{label}\nexposures: χ²/dof = {chi2[mm][k] / dof[mm]:.2f};  "
                f"4 measurements: χ² = {chi2_q:.1f}" + (" (2 dof)" if mm == "four" else ""),
                transform=ax.transAxes, va="top", fontsize=9, color=C["text"])
        ax.set_ylim(-lim, lim)
        ax.grid(axis="y", color="#ececec", lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        if row == 0:
            ax.set_title(names[k], fontsize=11, color=C["text"])
        if col == 0:
            ax.set_ylabel("residual (arcsec)")
        if row == 1:
            ax.set_xlabel("hours since first exposure")
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside lower center", ncol=2, frameon=False, fontsize=9)
print(f"  4 measurements x 2 axes about the 2-body fit: chi2 {joint_q:.2f} for 2 dof (8 values, 6 parameters), "
      f"p = {chi2_dist.sf(joint_q, 2):.2f}")
sub = f"2-body fit: {dlab}"
if truth:
    sub += f";  truth {truth['D_true']:.3f} AU;  fitted − truth = {(D - truth['D_true']) / sD:+.1f}σ"
fig.suptitle(f"{title}\n{sub}\ncentroid residuals vs. time; grey dashed: quarter boundaries; dotted: field transit",
             fontsize=11, color=C["text"])
fig.savefig(out, dpi=150)
print("wrote", out)
