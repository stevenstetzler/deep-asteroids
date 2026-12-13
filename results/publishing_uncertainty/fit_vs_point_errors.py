"""Compare the positional errors the 4-point ADES export would claim (from the tracklet fit) against the
measured errors of the points themselves, on one re-measured result (``remeasure.py``'s CSV), for #51.

1. Per-point SdssCentroid errors vs the scatter about a weighted straight line (chi2/dof).
2. What the 4 fit-interpolated export points would claim, and how correlated they are.
3. Four independent segments (quarters of the sequence): each one's weighted-mean position at its own
   weighted-mean time, tested against a line and against a quadratic.
4. Linear vs quadratic motion over the night.

Usage:  python fit_vs_point_errors.py deep-decam-A0b-ccd41-20190402-VR_24.csv
Positions are tangent-plane offsets in arcsec about the mean position (RA offsets include cos dec)."""
import csv
import sys

import numpy as np
from scipy import stats

rows = [r for r in csv.DictReader(open(sys.argv[1])) if r["found"] == "1" and r["centroid_flag"] == "0"]
f = lambda k: np.array([float(r[k]) for r in rows])  # noqa: E731
t = f("mjd_tai")
o = np.argsort(t)
t, ra, dec = t[o], f("centroid_ra_deg")[o], f("centroid_dec_deg")[o]
S = {"ra*cosdec": f("centroid_ra_cosdec_err_arcsec")[o], "dec": f("centroid_dec_err_arcsec")[o]}
Y = {"ra*cosdec": (ra - ra.mean()) * np.cos(np.radians(dec.mean())) * 3600, "dec": (dec - dec.mean()) * 3600}
dt = (t - t.mean()) * 24  # hours
segs = np.array_split(np.arange(len(t)), 4)
print(f"{len(rows)} good centroids over {np.ptp(dt):.2f} h; quarters of {[len(i) for i in segs]} exposures")


def wpoly(x, y, s, deg):
    A = np.vander(x, deg + 1, increasing=True)
    W = 1 / s**2
    cov = np.linalg.inv(A.T @ (A * W[:, None]))
    p = cov @ (A.T @ (W * y))
    return p, cov, y - A @ p


for k in Y:
    y, s = Y[k], S[k]
    W = 1 / s**2
    print(f"\n=== {k} ===")
    p1, cov1, r1 = wpoly(dt, y, s, 1)
    c1, d1 = np.sum(W * r1**2), len(y) - 2
    print(f"1. per-point error: median {np.median(s):.3f}\", rms {np.sqrt(np.mean(s**2)):.3f}\"; "
          f"scatter about a weighted line {np.std(r1):.3f}\"; chi2/dof {c1 / d1:.2f}")
    t4 = np.linspace(dt.min(), dt.max(), 4)
    A4 = np.vander(t4, 2, increasing=True)
    C4 = A4 @ cov1 @ A4.T
    sig4 = np.sqrt(np.diag(C4))
    print(f"2. 4 fit-interpolated export points claim {np.round(sig4, 4)}\" "
          f"(corr first/last {C4[0, 3] / (sig4[0] * sig4[3]):.2f}; all 4 come from one 2-parameter fit)")
    tr = np.array([np.sum(W[i] * dt[i]) / np.sum(W[i]) for i in segs])
    pos = np.array([np.sum(W[i] * y[i]) / np.sum(W[i]) for i in segs])  # = a segment line fit evaluated at tr
    err = np.array([1 / np.sqrt(np.sum(W[i])) for i in segs])
    for deg, name in ((1, "line"), (2, "quadratic")):
        _, _, r = wpoly(tr, pos, err, deg) if deg == 1 else (None, None, None)
        if deg == 2:  # 4 points, 3 params: use the per-point quadratic, evaluated per quarter
            _, _, rp = wpoly(dt, y, s, 2)
            r = np.array([np.sum(W[i] * rp[i]) / np.sum(W[i]) for i in segs])
            chi2, dof = np.sum((r / err) ** 2), 4
        else:
            chi2, dof = np.sum((r / err) ** 2), 2
        print(f"3. quarters about a {name}: residuals {np.round(r, 4)}\" vs errors {np.round(err, 4)}\"; "
              f"chi2 {chi2:.2f} ({dof} dof, p = {stats.chi2.sf(chi2, dof):.1e})")
    p2, cov2, r2 = wpoly(dt, y, s, 2)
    c2, d2 = np.sum(W * r2**2), len(y) - 3
    print(f"4. linear chi2/dof {c1 / d1:.3f} -> quadratic {c2 / d2:.3f}; delta chi2 {c1 - c2:.1f} "
          f"(1 param, p = {stats.chi2.sf(c1 - c2, 1):.1e}); curvature term {p2[2]:.4f} +- {np.sqrt(cov2[2, 2]):.4f} \"/h^2, "
          f"i.e. up to {abs(p2[2]) * (np.ptp(dt) / 2) ** 2:.3f}\" off a straight line over the span")
