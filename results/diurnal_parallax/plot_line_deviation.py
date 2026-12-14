"""Fit a straight line plus diurnal (topocentric) parallax to a re-measured result, and plot its position
residuals against time: (a) about a straight line fitted to the 4 per-quarter measurements and (b) about the
line + parallax model. See README.md in this directory for the method and results.

- **Per-quarter measurements** (PR #52's reporting scheme B). The sequence is split into 4 quarters. Each
  quarter's per-exposure centroids are fitted with a weighted line, evaluated at the mid-time of the
  quarter's middle exposure (a real exposure time), with the error from that fit's covariance.
- **Straight line.** The line through the 4 measurements matches a line through all exposures to within
  0.003", so it is drawn once.
- **Line + parallax.** A per-axis offset and rate, plus k times CTIO's geocentric position projected on
  the sky's east/north unit vectors, with k = 1/distance shared by RA and Dec. This tests whether Earth's
  rotation explains the track's curvature (Heinze & Metchev 2015, AJ 150, 124, Sect. 5.2-5.3; Fernandes
  et al. 2026, PSJ 7, 76).

Usage:  python plot_line_deviation.py deep-decam-A0b-ccd41-20190402-VR_24.csv [out.png]"""
import csv
import sys

import astropy.units as u
import matplotlib
import numpy as np
from astropy.coordinates import EarthLocation, Longitude
from astropy.time import Time
from astropy.utils import iers

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

iers.conf.auto_download = False  # 2019 is covered by astropy's bundled IERS-B table
CTIO = EarthLocation.from_geodetic(lon=-70.80653 * u.deg, lat=-30.16967 * u.deg, height=2207 * u.m)  # Blanco
AU_M = u.au.to(u.m)
ARCSEC = 180 / np.pi * 3600
C = {"line": "#257de0", "four": "#f47230", "quad": "#00b894", "par": "#257de0", "data": "#9c9c9c", "text": "#3a3a3a"}

path = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else path.replace(".csv", "_line_deviation.png")
rows = [r for r in csv.DictReader(open(path)) if r["found"] == "1" and r["centroid_flag"] == "0"]
f = lambda k: np.array([float(r[k]) for r in rows])  # noqa: E731
t = f("mjd_tai")
o = np.argsort(t)
t, ra, dec = t[o], f("centroid_ra_deg")[o], f("centroid_dec_deg")[o]
S = {"ra": f("centroid_ra_cosdec_err_arcsec")[o], "dec": f("centroid_dec_err_arcsec")[o]}
ra0, dec0 = np.mean(ra), np.mean(dec)
Y = {"ra": (ra - ra0) * np.cos(np.radians(dec0)) * 3600, "dec": (dec - dec0) * 3600}
h = (t - t[0]) * 24  # hours since the first exposure
segs = np.array_split(np.arange(len(t)), 4)

# Diurnal parallax: the observer's geocentric position, projected on the sky's east/north unit vectors
# at the field. Seen from the observer, an object at distance D shifts by -(r_obs . e)/D east and
# -(r_obs . n)/D north. P is that shift in arcsec for D = 1 AU.
times = Time(t, format="mjd", scale="tai")
r_obs = CTIO.get_gcrs(times).cartesian.xyz.to_value(u.m).T
a, d = np.radians(ra0), np.radians(dec0)
e_hat = np.array([-np.sin(a), np.cos(a), 0.0])
n_hat = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
P = {"ra": -(r_obs @ e_hat) / AU_M * ARCSEC, "dec": -(r_obs @ n_hat) / AU_M * ARCSEC}
lst = times.sidereal_time("apparent", longitude=CTIO.lon)
ha = Longitude(lst - Longitude(ra0 * u.deg), wrap_angle=180 * u.deg).hour
h_transit = np.interp(0.0, ha, h) if ha.min() < 0 < ha.max() else None


def wlsq(A, y, s):
    W = 1 / s**2
    cov = np.linalg.inv(A.T @ (A * W[:, None]))
    p = cov @ (A.T @ (W * y))
    return p, cov


def line(x):
    return np.column_stack([np.ones_like(x), x])


models = {"line": {}, "four": {}, "quad": {}}
quarters, four_at_q = {}, {}
for k in Y:
    y, s = Y[k], S[k]
    p, _ = wlsq(line(h), y, s)
    models["line"][k] = line(h) @ p
    # Each quarter is reported at its middle exposure's real mid-time (index len // 2): the quarter's own
    # weighted line, evaluated there, with the error from that fit's covariance.
    tq, yq, eq = [], [], []
    for i in segs:
        tm = h[i][len(i) // 2]
        pq, cq = wlsq(line(h[i] - tm), y[i], s[i])
        tq.append(tm)
        yq.append(pq[0])
        eq.append(np.sqrt(cq[0, 0]))
    tq, yq, eq = map(np.array, (tq, yq, eq))
    quarters[k] = (tq, yq, eq)
    p, _ = wlsq(line(tq), yq, eq)
    models["four"][k] = line(h) @ p
    four_at_q[k] = line(tq) @ p
    A = np.column_stack([np.ones_like(h), h, h**2])
    p, _ = wlsq(A, y, s)
    models["quad"][k] = A @ p

# Joint line + parallax fit: per-axis offset and rate, one shared k = 1/D (D in AU).
z = np.zeros_like(h)
A = np.vstack([np.column_stack([np.ones_like(h), h, z, z, P["ra"]]),
               np.column_stack([z, z, np.ones_like(h), h, P["dec"]])])
yy, ss = np.concatenate([Y["ra"], Y["dec"]]), np.concatenate([S["ra"], S["dec"]])
p, cov = wlsq(A, yy, ss)
k_inv, k_err = p[4], np.sqrt(cov[4, 4])
par = A @ p
models["par"] = {"ra": par[: len(h)], "dec": par[len(h):]}
chi2 = {m: {k: float(np.sum(((Y[k] - models[m][k]) / S[k]) ** 2)) for k in Y} for m in models}
npar = {"line": 2, "four": 2, "quad": 3, "par": 2.5}  # parallax: 5 parameters over 2 axes
dof = {m: {k: len(h) - npar[m] for k in Y} for m in models}

print(f"{len(h)} centroids over {h[-1]:.2f} h; transit at {h_transit if h_transit is None else round(h_transit, 2)} h "
      f"(hour angle {ha[0]:+.2f} to {ha[-1]:+.2f} h)")
for m in models:
    print(f"  {m:5s} chi2/dof  RA*cos(dec) {chi2[m]['ra'] / dof[m]['ra']:.3f}   Dec {chi2[m]['dec'] / dof[m]['dec']:.3f}"
          f"   (chi2 {chi2[m]['ra']:.1f}, {chi2[m]['dec']:.1f})")
print(f"  line + diurnal parallax: 1/D = {k_inv:.3f} +- {k_err:.3f} /AU  ->  D = {1 / k_inv:.2f} AU "
      f"(1-sigma range {1 / (k_inv + k_err):.2f}-{1 / (k_inv - k_err):.2f} AU)")
for k in Y:
    dev = models["par"][k] - models["line"][k]
    print(f"  {k}: parallax model's deviation from the single line: {dev.min():+.3f} to {dev.max():+.3f} arcsec")

# ---- figure: 3 rows (models) x 2 columns (axes) ----
fig, axes = plt.subplots(2, 2, figsize=(12, 7.2), sharex=True, sharey=True, constrained_layout=True)
names = {"ra": "RA·cos(Dec) residual (arcsec)", "dec": "Dec residual (arcsec)"}
rowdef = [("four", "about a straight line fitted to the 4 reported measurements"),
          ("par", f"about a line + diurnal parallax at a fitted distance, D = {1 / k_inv:.2f} AU "
                  f"({1 / (k_inv + k_err):.2f}–{1 / (k_inv - k_err):.2f})")]
for col, k in enumerate(("ra", "dec")):
    for row, (m, label) in enumerate(rowdef):
        ax = axes[row, col]
        res = Y[k] - models[m][k]
        ax.errorbar(h, res, yerr=S[k], fmt="o", ms=3, color=C["data"], ecolor=C["data"], elinewidth=0.6, alpha=0.4,
                    zorder=1, label="per-exposure centroid ±1σ")
        tq, yq, eq = quarters[k]
        model_q = np.interp(tq, h, models[m][k])
        ax.errorbar(tq, yq - model_q, yerr=eq, fmt="s", ms=7, color=C["text"], ecolor=C["text"], elinewidth=1.6,
                    capsize=3, zorder=4, label="the 4 reported measurements (one per quarter) ±1σ")
        ax.axhline(0, color=C[m], lw=2, zorder=2,
                   label="straight line fitted to the 4 reported measurements (zero line, top row)" if m == "four" else None)
        for b in segs[1:]:
            ax.axvline(h[b[0]] - 0.5 * (h[b[0]] - h[b[0] - 1]), color="#8a8a8a", lw=1.0, ls=(0, (6, 3)), zorder=0)
        if h_transit is not None:
            ax.axvline(h_transit, color=C["text"], lw=0.8, ls=":", zorder=0)
        if m == "four":  # show the parallax model relative to the straight line
            ax.plot(h, models["par"][k] - models["four"][k], color=C["par"], lw=2, zorder=3,
                    label=f"line + diurnal parallax, D = {1 / k_inv:.2f} AU (zero line, bottom row)")
        chi2_q = float(np.sum(((yq - model_q) / eq) ** 2))
        dof_q = {"four": "2 dof", "par": "2 + 2 values, 3 dof jointly"}.get(m, "")
        print(f"  {k}: 4 measurements about {m}: chi2 {chi2_q:.2f}")
        ax.text(0.01, 0.97, f"{label}\nexposures: χ²/dof = {chi2[m][k] / dof[m][k]:.2f};  "
                f"4 measurements: χ² = {chi2_q:.1f}" + (f" ({dof_q})" if m == "four" else ""),
                transform=ax.transAxes, va="top", fontsize=9, color=C["text"])
        ax.set_ylim(-0.42, 0.42)
        ax.grid(axis="y", color="#ececec", lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        if row == 0:
            ax.set_title(names[k].replace(" (arcsec)", ""), fontsize=11, color=C["text"])
        if col == 0:
            ax.set_ylabel("residual (arcsec)")
        if row == 1:
            ax.set_xlabel("hours since first exposure")
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside lower center", ncol=3, frameon=False, fontsize=9)
joint_q = sum(float(np.sum(((quarters[k][1] - np.interp(quarters[k][0], h, models["par"][k])) / quarters[k][2]) ** 2))
              for k in Y)
print(f"  4 measurements x 2 axes about line + parallax: chi2 {joint_q:.2f} for 3 dof (8 values, 5 parameters)")
fig.suptitle("deep-decam-A0b-ccd41-20190402-VR result 24: centroid residuals vs. time "
             f"(grey dashed: quarter boundaries; dotted: field transit)\nline + parallax fits RA and Dec together with one shared "
             f"distance: the 4 measurements' joint χ² = {joint_q:.1f} for 3 dof", fontsize=11, color=C["text"])
fig.savefig(out, dpi=150)
print("wrote", out)
