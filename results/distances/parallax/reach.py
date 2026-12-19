"""How far out can one night measure a distance? Fisher-matrix reach of the short-arc 2-body fit (shortarc.py).

For a simulated night (N exposures evenly spread over a span, centred on hour angle H0, field at declination dec,
object moving at `rate` along `angle`, measured from east toward north), the Jacobian of the
2-body model with respect to k = 1/D and the other 5 parameters gives sigma(1/D) for 1" per-axis errors. It
scales linearly with the per-exposure error sigma, so
    sigma(1/D) = sigma / (S_eff * sqrt(N)),    sigma_D / D = D * sigma(1/D),
where S_eff (arcsec at 1 AU) is the rms of the parallax curvature left once everything else the fit can absorb is
removed. S_eff is checked against the three measured nights first.

Usage:  python reach.py [out.png]"""
import csv
import os
import sys

import astropy.units as u
import matplotlib
import numpy as np
from astropy.coordinates import Longitude
from astropy.time import Time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shortarc import ARCSEC, CTIO, ShortArc  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = [1e-8, 1e-8, 1e-6, 1e-7, 1e-7, 1e-6]  # finite-difference steps: rad, rad, 1/AU, rad/day x2, AU/day


def sigma_k(sa, p):
    """sigma(1/D) in 1/AU for the errors in sa.sig, at parameters p (distance as D)."""
    def m(q):
        qq = q.copy()
        qq[2] = 1 / q[2]
        return sa.model(qq) / sa.sig
    q = np.array(p, float)
    q[2] = 1 / q[2]
    J = np.column_stack([(m(q + d) - m(q - d)) / (2 * d[i]) for i, d in enumerate(np.diag(STEPS))])
    return np.sqrt(np.linalg.inv(J.T @ J)[2, 2])


def s_eff(sk, n):
    """Usable curvature (arcsec rms at 1 AU) from sigma(1/D) at 1" errors and N exposures."""
    return 1 / (sk * np.sqrt(n))


def simulated_night(H0_h, dec_deg, angle_deg, span_h=4.2, n=100, D=1.0, rate_deg_day=0.2, mid_utc=58577.30):
    """sigma(1/D) [1/AU] for 1" errors. The field's RA is chosen so its hour angle at mid-night is H0."""
    t = Time(mid_utc + np.linspace(-span_h / 2, span_h / 2, n) / 24, format="mjd", scale="utc")
    lst = Time(mid_utc, format="mjd", scale="utc").sidereal_time("apparent", longitude=CTIO.lon)
    ra = (lst.deg - 15 * H0_h) % 360
    sa = ShortArc(t, np.full(n, ra), np.full(n, dec_deg))
    mu = np.radians(rate_deg_day)
    a = np.radians(angle_deg)
    return sigma_k(sa, [np.radians(ra), np.radians(dec_deg), D, mu * np.cos(a), mu * np.sin(a), 0.0])


def measured_night(path):
    """Geometry and S_eff of a re-measured night, from its own 2-body fit (unit errors)."""
    rows = sorted((r for r in csv.DictReader(open(path)) if r["found"] == "1" and r["centroid_flag"] == "0"),
                  key=lambda r: float(r["mjd_tai"]))
    f = lambda k: np.array([float(r[k]) for r in rows])  # noqa: E731
    t = Time(f("mjd_tai"), format="mjd", scale="tai")
    sa = ShortArc(t, f("centroid_ra_deg"), f("centroid_dec_deg"))
    p, _ = sa.fit()
    lst = t.sidereal_time("apparent", longitude=CTIO.lon)
    H = Longitude(lst - Longitude(np.degrees(sa.ra_c) * u.deg), wrap_angle=180 * u.deg).hour
    return dict(n=len(rows), sk=sigma_k(sa, p), H0=0.5 * (H[0] + H[-1]), span=(t.mjd[-1] - t.mjd[0]) * 24,
                dec=np.degrees(sa.dec_c), angle=np.degrees(np.arctan2(p[4], p[3])), rate=np.degrees(np.hypot(p[3], p[4])))


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "reach.png")
    nights = {"example #24": ("deep-decam-A0b-ccd41-20190402-VR_24.csv", 1.949, 0.300),
              "2019 GP3": ("deep-decam-A0c-ccd29-20190403-VR_11.csv", 0.5019, 0.0146),
              "synthetic 4478565": ("deep-decam-A1a-ccd20-20210516-VR_13.csv", 0.8579, 0.0070),
              "snr_3 ccd42 #0": ("deep-decam-A0b-ccd42-20190402-VR_0.csv", 1.7913, 0.2561),
              "snr_3 ccd41 #49": ("deep-decam-A0b-ccd41-20190402-VR_49.csv", 1.8882, 0.4545),
              "2019 LP27": ("deep-decam-A1a-ccd37-20190602-VR_5.csv", 1.1906, 0.3156),
              "synthetic 2221093": ("deep-decam-A1a-ccd58-20190602-VR_2.csv", 1.1737, 0.0024)}
    meas = {}
    print("check: S_eff of each measured night vs a simulated night with the same geometry")
    for name, (path, D, sD) in nights.items():
        g = measured_night(os.path.join(HERE, path))
        sim = s_eff(simulated_night(g["H0"], g["dec"], g["angle"], g["span"], g["n"], D, g["rate"]), g["n"])
        g.update(S=s_eff(g["sk"], g["n"]), sim=sim, D=D, frac=sD / D)
        g["sig_eff"] = g["frac"] / (D * g["sk"])  # the per-exposure error the measured sigma_D implies
        meas[name] = g
        print(f"  {name:18s} N={g['n']:3d} span {g['span']:.1f} h H0 {g['H0']:+.2f} h dec {g['dec']:+.1f} "
              f"motion {g['angle']:+.0f} deg {g['rate']:.2f} deg/day:  S_eff measured {g['S']:.3f}\"  simulated {sim:.3f}\"")
    ref = dict(H0_h=0.9, dec_deg=-12.0, angle_deg=160.0, span_h=4.2, n=100)
    print("dependence of S_eff on the assumed distance (reference night):",
          {D: round(s_eff(simulated_night(**ref, D=D), 100), 4) for D in (0.3, 1.0, 3.0)})

    # ---- figure ----
    C_text, C_grid = "#3a3a3a", "#ececec"
    ramp = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e"]  # ordinal blue, larger error = darker
    cat = ["#257de0", "#f47230", "#00b894"]
    from matplotlib.colors import LinearSegmentedColormap
    blues = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
    fig, axes = plt.subplots(1, 3, figsize=(17.5, 5.6), constrained_layout=True, gridspec_kw={"wspace": 0.08})

    # (a) fractional distance error vs distance, reference night
    ax = axes[0]
    sk_ref = simulated_night(**ref)
    S_ref = s_eff(sk_ref, ref["n"])
    D = np.logspace(np.log10(0.05), np.log10(10), 200)
    sigmas = [0.03, 0.065, 0.09, 0.2, 0.4]
    for s, c in zip(sigmas, ramp):
        ax.plot(D, D * sk_ref * s, color=c, lw=2, label=f'σ = {s}"')
        print(f"  reference night, sigma {s}\": sigma(1/D) {sk_ref * s:.3f} /AU, 10% distance to {0.1 / (sk_ref * s):.2f} AU,"
              f" 3-sigma detection to {1 / (3 * sk_ref * s):.1f} AU")
    for y, lab in ((0.1, "10% distance"), (1 / 3, "3σ detection")):
        ax.axhline(y, color="#8a8a8a", lw=1, ls=(0, (6, 3)))
        # 3-sigma label sits left of the measured points, right of the legend
        ax.text(*((9.5, y * 1.08) if y < 0.2 else (0.33, y * 1.08)), lab, color=C_text, fontsize=9,
                ha="right" if y < 0.2 else "left")
    for name, g in meas.items():
        ax.plot(g["D"], g["frac"], "o", ms=8, color=C_text, mec="white", mew=1.5, zorder=5)
        # the three ~1.9 AU nights sit close together: label them in the empty lower right, with leader lines
        stack = {"snr_3 ccd41 #49": 0.05, "example #24": 0.028, "snr_3 ccd42 #0": 0.0155}
        text = f"{name}\n(own night; σ_eff {g['sig_eff']:.2g}\")"
        if name in stack:
            ax.annotate(text, (g["D"], g["frac"]), xytext=(3.0, stack[name]), va="center", fontsize=8, color=C_text,
                        arrowprops=dict(arrowstyle="-", color="#8a8a8a", lw=0.7, shrinkA=2, shrinkB=4, relpos=(0, 0.5)))
        else:
            left = name == "2019 LP27"  # sits among the ~1.9 AU labels: put it on the left
            ax.annotate(text, (g["D"], g["frac"]), textcoords="offset points", xytext=(6, 6) if left else (7, -16),
                        fontsize=8, color=C_text,
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85) if left else None)
    ax.set(xscale="log", yscale="log", xlim=(0.05, 10), ylim=(0.001, 1.5), xlabel="distance from the observer D (AU)",
           ylabel="fractional distance error σ_D / D")
    ax.legend(title="per-exposure error", frameon=False, fontsize=9, title_fontsize=9, loc="upper left")
    ax.set_title(f"(a) reach for a 4.2 h night, N = 100, H₀ = +0.9 h,\nδ = −12°, motion axis 160° "
                 f"(S_eff = {S_ref:.3f}\" at 1 AU)", fontsize=10, color=C_text)

    # (b) usable curvature vs central hour angle and axis of motion
    ax = axes[1]
    H0s = np.linspace(-4, 4, 33)
    angs = np.arange(0, 181, 10)
    grid = np.array([[s_eff(simulated_night(H, -12.0, a, 4.2, 100), 100) for H in H0s] for a in angs])
    im = ax.pcolormesh(H0s, angs, grid, cmap=blues, shading="nearest", vmin=0)
    cs = ax.contour(H0s, angs, grid, levels=[0.05, 0.1, 0.2], colors="white", linewidths=1)
    ax.clabel(cs, fmt=lambda v: f'{v:.2f}"', fontsize=8)
    fig.colorbar(im, ax=ax, label="usable curvature S_eff at 1 AU (arcsec rms)", shrink=0.9)
    for name, g in meas.items():
        a = g["angle"] % 180
        ax.plot(g["H0"], a, "o", ms=8, color="#f47230", mec="white", mew=1.5, zorder=5)
        ax.annotate(f"{name}: {g['S']:.3f}\"\n(δ {g['dec']:+.0f}°, {g['span']:.1f} h)", (g["H0"], a),
                    textcoords="offset points", xytext=(-7, -22) if name.startswith("example") else (7, -26) if name == "2019 LP27" else (7, 3),
                    ha="right" if name.startswith("example") else "left", fontsize=8, color=C_text,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.8))
    ax.set(xlabel="hour angle at the middle of the night H₀ (h)",
           ylabel="axis of motion (degrees from east toward north, mod 180)", yticks=range(0, 181, 30))
    ax.set_title("(b) geometry: 4.2 h night, δ = −12°, N = 100\n(0°/180° = E–W, 90° = N–S; points: measured nights)",
                 fontsize=10, color=C_text)

    # (c) usable curvature vs length of the night, median over motion axes
    ax = axes[2]
    spans = np.linspace(1, 8, 15)
    for dec, c in ((0.0, cat[0]), (-15.0, cat[1]), (-30.0, cat[2])):
        S = [np.median([s_eff(simulated_night(0.0, dec, a, sp, 100), 100) for a in range(0, 180, 15)]) for sp in spans]
        ax.plot(spans, S, color=c, lw=2, label=f"δ = {dec:+.0f}°")
        print(f"  span scan dec {dec:+.0f}: " + ", ".join(f"{sp:.0f}h {v:.3f}" for sp, v in zip(spans[::2], S[::2])))
    ax.set(xlabel="length of the night's sequence (h)", ylabel="usable curvature S_eff at 1 AU (arcsec rms)",
           yscale="log")
    ax.set_title("(c) night length: centred on transit, N = 100,\nmedian over axes of motion", fontsize=10,
                 color=C_text)
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    for ax in axes:
        if ax is not axes[1]:
            ax.grid(color=C_grid, lw=0.6, which="both")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.suptitle("Single-night distance reach of the 2-body fit: σ(1/D) = σ / (S_eff √N),  σ_D/D = D σ(1/D)",
                 fontsize=12, color=C_text)
    fig.savefig(out, dpi=150)
    print("wrote", out)
