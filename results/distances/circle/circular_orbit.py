"""Compare two single-night distance estimates for the three results:

1. **Circular-orbit method** (Ivezic et al. 2001, AJ 122, 2749, App. A-B, after Jedicke 1996). From the position
   and angular rates alone, find the distance Delta along the line of sight at which some radial velocity makes
   the heliocentric velocity exactly circular: v perpendicular to r and |v|^2 = GM/R. This is the exact-geometry
   form of their 4-equation system in (R, i, Omega, dDelta/dt); i and Omega follow from r x v. When there
   are several roots, the one with the lowest inclination is kept (the others here are at i > 60 deg). Their empirical
   debiasing (App. B, calibrated on |phi| < 15 deg) is applied as R_best = R_app (1.16 - 0.03 R_app), with
   Delta_best the distance along the line of sight at R_best, and a_best = a_app (1.085 - 0.03 a_app). Quoted
   scatter: sigma_R = 0.28 AU, sigma_a = 0.07 AU. Rates are corrected for Earth's rotation (our fit's rates are
   relative to CTIO's own velocity); a variant without that correction is also printed.
2. **Diurnal parallax** (../parallax/shortarc.py): the night's 2-body fit, whose 6-parameter state also gives a, e, i.

Errors on both come from 1000 draws of the fit parameters from their covariance (scaled by sqrt(chi2/dof)).

Usage:  python circular_orbit.py [out.png]"""
import os
import sys

import astropy.units as u
import matplotlib
import numpy as np
from astropy.coordinates import get_body_barycentric_posvel
from astropy.time import Time
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
PARALLAX = os.path.join(os.path.dirname(HERE), "parallax")  # the model and the re-measured results live there
sys.path.insert(0, PARALLAX)
from shortarc import GM_SUN, ShortArc, east_north, elements, heliocentric_state, load_fit, to_ecliptic, unit  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

KMS = (u.au / u.day).to(u.km / u.s)
RESULTS = [
    ("example #24 (unidentified)", "deep-decam-A0b-ccd41-20190402-VR_24.csv", None),
    ("snr_3 ccd42 #0 (unidentified)", "deep-decam-A0b-ccd42-20190402-VR_0.csv", None),
    ("snr_3 ccd41 #49 (unidentified)", "deep-decam-A0b-ccd41-20190402-VR_49.csv", None),
    ("2019 GP3", "deep-decam-A0c-ccd29-20190403-VR_11.csv",
     # JPL Horizons at the fit's mean time (MJD 58577.32248 UTC): observer distance from W84, heliocentric distance,
     # and osculating heliocentric elements (ecliptic J2000)
     dict(Delta=0.49461, R=1.46460, a=1.86600, e=0.45999, i=8.853, source="JPL Horizons")),
    ("synthetic 4478565", "deep-decam-A1a-ccd20-20210516-VR_13.csv", "deep-decam-A1a-ccd20-20210516-VR_13_truth_injected.csv"),
    # 20190602 A1a: within 1 deg of opposition, inside Ivezic et al.'s calibration range
    ("2019 LP27", "deep-decam-A1a-ccd37-20190602-VR_5.csv",
     # JPL Horizons at the fit's mean time (MJD 58637.11010 UTC); near aphelion (true anomaly 158 deg)
     dict(Delta=1.07144, R=2.08563, a=2.760950274e8 / 1.495978707e8, e=0.14345, i=20.436, source="JPL Horizons")),
    ("synthetic 2221093", "deep-decam-A1a-ccd58-20190602-VR_2.csv", "deep-decam-A1a-ccd58-20190602-VR_2_truth_injected.csv"),
]


def frame(sa, geocentric=False):
    """Observer and Sun position/velocity (barycentric, AU and AU/day) at t0."""
    t = Time(sa.t0, format="mjd", scale="utc")
    ps, vs = get_body_barycentric_posvel("sun", t)
    if geocentric:
        pe, ve = get_body_barycentric_posvel("earth", t)
        O, V = pe.xyz.to_value(u.au), ve.xyz.to_value(u.au / u.day)
    else:
        O, V = sa.O0, sa.VO
    return O, V, ps.xyz.to_value(u.au), vs.xyz.to_value(u.au / u.day)


def circular(p, O, VO, S, VS, grid=np.logspace(-2, 1, 3000)):
    """All distances Delta (AU) at which a circular heliocentric orbit matches the position and angular rates.
    Returns a list of dicts with Delta, R, dDelta/dt and inclination."""
    ra0, dec0, _, mua, mud, _ = p
    uu = unit(ra0, dec0)
    e0, n0 = east_north(ra0, dec0)
    w = mua * e0 + mud * n0
    vb = VO - VS

    def state(D):
        r = O + D * uu - S
        Ddot = -((vb + D * w) @ r) / (uu @ r)  # makes v perpendicular to r
        v = vb + Ddot * uu + D * w
        return r, v, Ddot

    def f(D):
        r, v, _ = state(D)
        return v @ v - GM_SUN / np.linalg.norm(r)

    fs = np.array([f(D) for D in grid])
    out = []
    for j in np.nonzero(np.sign(fs[:-1]) != np.sign(fs[1:]))[0]:
        D = brentq(f, grid[j], grid[j + 1], xtol=1e-12)
        r, v, Ddot = state(D)
        h = to_ecliptic(np.cross(r, v))
        out.append(dict(Delta=D, R=np.linalg.norm(r), Ddot=Ddot, i=np.degrees(np.arccos(h[2] / np.linalg.norm(h)))))
    return out


def delta_at_R(p, O, S, R):
    """Distance along the line of sight at heliocentric distance R (the far root)."""
    uu = unit(p[0], p[1])
    b = (O - S) @ uu
    disc = b * b - ((O - S) @ (O - S) - R * R)
    return -b + np.sqrt(disc) if disc >= 0 else np.nan


def speeds(p, O, VO, S, VS, D):
    """Heliocentric speed implied at distance D (with the radial velocity that makes v perpendicular to r), and the
    circular speed at that R; km/s."""
    ra0, dec0, _, mua, mud, _ = p
    uu = unit(ra0, dec0)
    e0, n0 = east_north(ra0, dec0)
    w = mua * e0 + mud * n0
    r = O + D[:, None] * uu - S
    vb = VO - VS
    Ddot = -np.einsum("ij,ij->i", vb + D[:, None] * w, r) / (r @ uu)
    v = vb + Ddot[:, None] * uu + D[:, None] * w
    return np.linalg.norm(v, axis=1) * KMS, np.sqrt(GM_SUN / np.linalg.norm(r, axis=1)) * KMS


def geometry(p, O, S):
    """Angle from opposition in ecliptic longitude (phi), ecliptic latitude (beta), solar elongation; degrees."""
    uu = to_ecliptic(unit(p[0], p[1]))
    anti = to_ecliptic((O - S) / np.linalg.norm(O - S))
    lam, beta = np.degrees(np.arctan2(uu[1], uu[0])), np.degrees(np.arcsin(uu[2]))
    lam_a = np.degrees(np.arctan2(anti[1], anti[0]))
    phi = (lam - lam_a + 180) % 360 - 180
    return phi, beta, 180 - np.degrees(np.arccos(uu @ anti))


def pct(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return np.percentile(x, [16, 50, 84]) if len(x) else np.array([np.nan] * 3)


def fmt(q, digits=3):
    lo, med, hi = q
    return f"{med:.{digits}f} (+{hi - med:.{digits}f}/-{med - lo:.{digits}f})"


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "circular_orbit.png")
    rng = np.random.default_rng(1)
    summary = []
    for name, path, truth in RESULTS:
        sa, p, cov, rows = load_fit(os.path.join(PARALLAX, path))
        O, VO, S, VS = frame(sa)
        Og, VOg, _, _ = frame(sa, geocentric=True)
        phi, beta, elong = geometry(p, O, S)
        draws = rng.multivariate_normal(p, cov, 1000)
        # circular-orbit method
        sol = circular(p, O, VO, S, VS)
        sol_g = circular(p, Og, VOg, S, VS)
        c_main = min(sol, key=lambda s: s["i"])  # the other roots are near-polar or retrograde: take the lowest inclination
        mc_c = []
        for q in draws:
            s = circular(q, O, VO, S, VS, grid=np.logspace(np.log10(c_main["Delta"]) - 0.3, np.log10(c_main["Delta"]) + 0.3, 200))
            s = min(s, key=lambda x: abs(np.log(x["Delta"] / c_main["Delta"])), default=None)  # the root that moved from c_main
            mc_c.append((s["Delta"], s["R"]) if s else (np.nan, np.nan))
        mc_c = np.array(mc_c)
        R_app = c_main["R"]
        R_best = R_app * (1.16 - 0.03 * R_app)
        a_best = R_app * (1.085 - 0.03 * R_app)
        D_best = delta_at_R(p, O, S, R_best)
        # parallax 2-body fit
        mc_p = []
        for q in draws:
            r, v = heliocentric_state(sa, q)
            mc_p.append((q[2], np.linalg.norm(r)) + elements(r, v))
        mc_p = np.array(mc_p)
        r, v = heliocentric_state(sa, p)
        el = elements(r, v)
        # truth
        if isinstance(truth, str):
            tr = np.loadtxt(os.path.join(PARALLAX, truth), delimiter=",", skiprows=1)
            tr = tr[[int(np.argmin(np.abs(tr[:, 0] - m))) for m in sa.mjd]]
            tsa = ShortArc(Time(sa.mjd, format="mjd", scale="utc"), tr[:, 2], tr[:, 3])
            tp, _ = tsa.fit()
            tr_, tv_ = heliocentric_state(tsa, tp)
            truth = dict(zip(("a", "e", "i"), elements(tr_, tv_)), Delta=tp[2], R=np.linalg.norm(tr_),
                         source="2-body fit of the noise-free injected positions")
        print(f"\n=== {name}: {len(rows)} exposures; phi {phi:+.1f} deg from opposition, beta {beta:+.1f} deg, "
              f"elongation {elong:.1f} deg; rate {np.degrees(np.hypot(p[3], p[4])):.3f} deg/day")
        print(f"  circular roots (rotation-corrected): " + ", ".join(f"Delta {s['Delta']:.4f} R {s['R']:.4f} i {s['i']:.1f}" for s in sol))
        print(f"  circular roots (no rotation correction): " + ", ".join(f"Delta {s['Delta']:.4f} R {s['R']:.4f}" for s in sol_g))
        print(f"  circular, raw: Delta {fmt(pct(mc_c[:, 0]), 4)}  R = a {fmt(pct(mc_c[:, 1]), 4)}  i {c_main['i']:.1f} deg")
        print(f"  circular, debiased (Ivezic App. B): R_best {R_best:.3f} +- 0.28 AU -> Delta_best {D_best:.3f} "
              f"[{delta_at_R(p, O, S, R_best - 0.28):.3f}, {delta_at_R(p, O, S, R_best + 0.28):.3f}]; "
              f"a_best {a_best:.3f} +- 0.07 AU")
        print(f"  parallax 2-body fit: Delta {fmt(pct(mc_p[:, 0]), 4)}  R {fmt(pct(mc_p[:, 1]), 3)}  a {fmt(pct(mc_p[:, 2]), 3)}"
              f"  e {fmt(pct(mc_p[:, 3]), 3)}  i {fmt(pct(mc_p[:, 4]), 2)}   (best fit a {el[0]:.3f} e {el[1]:.3f} i {el[2]:.2f})")
        if truth:
            print(f"  truth ({truth['source']}): Delta {truth['Delta']:.4f}  R {truth['R']:.4f}  a {truth['a']:.3f}  "
                  f"e {truth['e']:.3f}  i {truth['i']:.2f}")
        summary.append(dict(name=name, sa=sa, p=p, frame=(O, VO, S, VS), sol=sol, c_main=c_main, D_best=D_best,
                            R_best=R_best, mc_c=mc_c, mc_p=mc_p, truth=truth, phi=phi))

    # ---- figure: implied vs circular speed along the line of sight ----
    C = {"par": "#257de0", "circ": "#f47230", "truth": "#00b894", "text": "#3a3a3a", "grey": "#8a8a8a"}
    fig, axes = plt.subplots(3, 3, figsize=(16, 15), constrained_layout=True)
    # rows: the three 20190402 results; the two at phi 16-25 deg with truth; the two near opposition (20190602)
    slots = [0, 1, 2, 3, 4, 6, 7]
    axes = axes.ravel()
    for k, ax in enumerate(axes):
        ax.set_visible(k in slots[:len(summary)])
    axes = axes[slots[:len(summary)]]
    for ax, s in zip(axes, summary):
        D = np.logspace(-2, np.log10(8), 800)
        vi, vc = speeds(s["p"], *s["frame"], D)
        ax.plot(D, vi, color=C["text"], lw=2, label="heliocentric speed implied by the rates (v ⊥ r)")
        ax.plot(D, vc, color=C["grey"], lw=2, ls=(0, (5, 2)), label="circular speed at that R")
        lo, med, hi = pct(s["mc_p"][:, 0])
        ax.axvspan(lo, hi, color=C["par"], alpha=0.25, lw=0)
        ax.axvline(med, color=C["par"], lw=2, label="diurnal parallax: fitted Δ (band: ±1σ)")
        for sol in s["sol"]:
            chosen = sol is s["c_main"]
            ax.plot(sol["Delta"], np.sqrt(GM_SUN / sol["R"]) * KMS, "o", ms=8, zorder=5,
                    color=C["circ"] if chosen else "white", mec=C["circ"] if not chosen else "white", mew=1.5,
                    label="circular-orbit solution (lowest i)" if chosen else "other circular root (i > 60°)")
        if np.isfinite(s["D_best"]):
            ax.axvline(s["D_best"], color=C["circ"], lw=1.6, ls=(0, (2, 2)), label="circular, debiased (Ivezić App. B)")
        if s["truth"]:
            ax.axvline(s["truth"]["Delta"], color=C["truth"], lw=2, ls=(0, (6, 2)), label="truth Δ")
        ax.set(xscale="log", xlim=(0.01, 8), ylim=(0, 60), xlabel="distance from the observer Δ (AU)")
        title = f"{s['name']}  (φ = {s['phi']:+.0f}° from opposition)"
        if s["truth"]:
            t = s["truth"]
            title += f"\ntruth: Δ {t['Delta']:.3f}, a {t['a']:.2f}, e {t['e']:.2f}, i {t['i']:.1f}°"
        ax.set_title(title, fontsize=10, color=C["text"])
        ax.grid(color="#ececec", lw=0.6, which="both")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    for ax in axes[[0, 3, 5]]:
        ax.set_ylabel("heliocentric speed (km/s)")
    handles, labels = [], []
    for ax in axes:
        for h, lab in zip(*ax.get_legend_handles_labels()):
            if lab not in labels:
                handles.append(h)
                labels.append(lab)
    fig.legend(handles, labels, loc="outside lower center", ncol=3, frameon=False, fontsize=9)
    fig.suptitle("Single-night distance: circular-orbit assumption (Ivezić et al. 2001) vs. diurnal parallax\n"
                 "a circular solution is where the implied speed meets the circular speed", fontsize=12, color=C["text"])
    fig.savefig(out, dpi=150)
    print("\nwrote", out)
