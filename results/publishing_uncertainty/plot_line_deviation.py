"""Plot the example result's position residuals against time about (a) one straight line, (b) four
separate lines (one per quarter of the sequence) and (c) a quadratic. Also fit a diurnal-parallax model:
a line plus k times the topocentric displacement of CTIO from the geocentre, projected on the sky, with
k = 1/distance shared by RA and Dec. This tests whether Earth's rotation explains the curvature
(Heinze & Metchev 2015, AJ 150, 124, Sect. 5.2-5.3; Fernandes et al. 2026, PSJ 7, 76).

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
C = {"line": "#257de0", "four": "#f47230", "quad": "#00b894", "data": "#9c9c9c", "text": "#3a3a3a"}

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
for k in Y:
    y, s = Y[k], S[k]
    p, _ = wlsq(line(h), y, s)
    models["line"][k] = line(h) @ p
    four = np.empty_like(y)
    for i in segs:
        p, _ = wlsq(line(h[i]), y[i], s[i])
        four[i] = line(h[i]) @ p
    models["four"][k] = four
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
npar = {"line": 2, "four": 8, "quad": 3, "par": 2.5}  # parallax: 5 parameters over 2 axes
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
nb = 10
bins = np.array_split(np.arange(len(h)), nb)
fig, axes = plt.subplots(3, 2, figsize=(12, 9.5), sharex=True, sharey=True, constrained_layout=True)
names = {"ra": "RA·cos(Dec) residual (arcsec)", "dec": "Dec residual (arcsec)"}
rowdef = [("line", "about one straight line"), ("four", "about four separate lines (one per quarter)"),
          ("quad", "about a quadratic")]
for col, k in enumerate(("ra", "dec")):
    for row, (m, label) in enumerate(rowdef):
        ax = axes[row, col]
        res = Y[k] - models[m][k]
        ax.errorbar(h, res, yerr=S[k], fmt="o", ms=3, color=C["data"], ecolor=C["data"], elinewidth=0.6, alpha=0.4,
                    zorder=1, label="per-exposure centroid ±1σ")
        bh = [np.average(h[i], weights=1 / S[k][i] ** 2) for i in bins]
        br = [np.average(res[i], weights=1 / S[k][i] ** 2) for i in bins]
        be = [1 / np.sqrt(np.sum(1 / S[k][i] ** 2)) for i in bins]
        ax.errorbar(bh, br, yerr=be, fmt="s", ms=6, color=C["text"], ecolor=C["text"], elinewidth=1.4, capsize=2,
                    zorder=4, label=f"weighted mean of {min(map(len, bins))}–{max(map(len, bins))} exposures ±1σ")
        ax.axhline(0, color=C[m], lw=2, zorder=2, label="one straight line (the zero line in the top row)" if m == "line" else None)
        for b in segs[1:]:
            ax.axvline(h[b[0]] - 0.5 * (h[b[0]] - h[b[0] - 1]), color="#8a8a8a", lw=1.0, ls=(0, (6, 3)), zorder=0)
        if h_transit is not None:
            ax.axvline(h_transit, color=C["text"], lw=0.8, ls=":", zorder=0)
        if m == "line":  # show the other models relative to the single line
            for i in segs:
                ax.plot(h[i], models["four"][k][i] - models["line"][k][i], color=C["four"], lw=2, zorder=3,
                        label="four lines" if i is segs[0] else None)
            ax.plot(h, models["quad"][k] - models["line"][k], color=C["quad"], lw=2, zorder=3, label="quadratic")
            ax.plot(h, models["par"][k] - models["line"][k], color=C["text"], lw=1.5, ls="--", zorder=3,
                    label=f"line + diurnal parallax (D = {1 / k_inv:.2f} AU)")
        ax.text(0.01, 0.97, f"{label}: χ²/dof = {chi2[m][k] / dof[m][k]:.2f}", transform=ax.transAxes, va="top",
                fontsize=9.5, color=C["text"])
        ax.set_ylim(-0.42, 0.42)
        ax.grid(axis="y", color="#ececec", lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        if row == 0:
            ax.set_title(names[k].replace(" (arcsec)", ""), fontsize=11, color=C["text"])
        if col == 0:
            ax.set_ylabel("residual (arcsec)")
        if row == 2:
            ax.set_xlabel("hours since first exposure")
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside lower center", ncol=3, frameon=False, fontsize=9)
fig.suptitle("deep-decam-A0b-ccd41-20190402-VR result 24: centroid residuals vs. time "
             "(grey dashed: quarter boundaries; dotted: field transit)", fontsize=11, color=C["text"])
fig.savefig(out, dpi=150)
print("wrote", out)
