"""Single-night distance accuracy from ephemerides: every crossmatched mpchecker and synthetic object on five nights.

No re-measurement. For each object the true positions at the night's exposures come from deep-db
(`mpchecker_ephemeris`, or the injected RA/Dec in `synthetic_object_ephemeris`). Then:

1. **Truth.** A noise-free 2-body fit of those positions (shortarc.py) gives the true distance, the heliocentric
   state and the osculating a, e, i. Checked against JPL Horizons for 2019 LP27 to 0.05% in distance
   (README), and for a sample on every night by horizons_check.py.
2. **Per-exposure error model** (calibrated on the seven re-measured objects in this directory):
   - SNR = 5 x 10^(-0.4 (m - 24.35)), with m the result's measured magnitude (`result_statistics.median_mag`)
     and 24.35 the untrailed 5-sigma depth of the nights measured so far;
   - sigma = k / SNR per axis, k = 0.85" for synthetics (injected untrailed) and k = max(0.85, 0.3 + 0.75 L)"
     for real objects trailing L" in the 120 s exposure.
   Scatter about this model is ~0.25 dex. Results are also given per unit error (S_eff) so they can be rescaled.
3. **Parallax fit accuracy:** the Fisher error sigma(1/D) at the model error (reach.py's sigma_k), and K noisy
   realizations refitted with the full fit, for bias and pull.
4. **Circular-orbit method** (../circle/circular_orbit.py) on the noise-free rates: raw lowest-inclination root and the
   Ivezic et al. App. B debiased distance.

Usage (inside a Slurm job; uses $SLURM_CPUS_PER_TASK processes):
    python ephemeris_survey.py objects    # object list + truth fits -> ephemeris_survey_objects.csv
    python ephemeris_survey.py analyze    # error model, Fisher, noisy fits, circular -> ephemeris_survey.csv
    python ephemeris_survey.py plot       # summary tables (stdout) and ephemeris_survey.png

DEEP_DB overrides the deep-db SQLite path; DEEP_ASTEROIDS_DB the results database (SQLite path)."""
import csv
import os
import sqlite3
import sys
from multiprocessing import Pool

import astropy.units as u
import numpy as np
from astropy.coordinates import Longitude
from astropy.time import Time
from astropy.utils import iers

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "circle"))
from shortarc import CTIO, ShortArc, elements, heliocentric_state  # noqa: E402
from reach import sigma_k  # noqa: E402
from circular_orbit import circular, delta_at_R, frame, geometry  # noqa: E402

iers.conf.auto_download = False
HERE = os.path.dirname(os.path.abspath(__file__))
DEEP_DB = os.environ.get("DEEP_DB", "/gscratch/dirac/stevengs/claude/.cache/deep_db/deep_database.sqlite")
RESULTS_DB = os.environ.get("DEEP_ASTEROIDS_DB",
                            "/mmfs1/gscratch/dirac/stevengs/claude/deep_asteroids_full_survey_ro.sqlite")
NIGHTS = [("20190602", "A1a"), ("20210903", "B1f"), ("20190507", "A0b"), ("20190928", "B1c"), ("20190402", "A0b")]
M5, K_SYN, EXPTIME_S = 24.35, 0.85, 120.0
N_NOISY = 10
OBJ_CSV, OUT_CSV = os.path.join(HERE, "ephemeris_survey_objects.csv"), os.path.join(HERE, "ephemeris_survey.csv")


def ro(path, immutable=False):
    return sqlite3.connect(f"file:{path}?mode=ro" + ("&immutable=1" if immutable else ""), uri=True)


def night_exposures(dd, night, field):
    """deep-db exposure ids -> midpoint MJD (UTC) of the night's VR sequence on the field."""
    return dict(dd.execute("""select e.id, e.midpoint_mjd from exposure e join night n on n.id = e.night_id
        join field f on f.id = e.field_id where n.night = ? and f.name = ? and e.band = 'VR'
        and e.midpoint_mjd is not null""", (int(night), field)).fetchall())


def matched_objects(rdb, night, field):
    """Distinct mpchecker / synthetic objects crossmatched (mean separation < 1") to a result on the night."""
    rows = rdb.execute(f"""select k.source, k.deep_db_mpc_object_id, k.deep_db_synthetic_object_id,
        coalesce(k.provid, k.name, k.permid), k.orbit_id, k.component, k.mag, rs.median_mag, s.run_id, r.result_num,
        x.mean_sep_arcsec from crossmatch x join result r on x.result_id = r.id join search s on r.search_id = s.id
        join known_tracklet k on k.id = x.known_tracklet_id left join result_statistics rs on rs.result_id = r.id
        where s.run_id like 'deep-decam-{field}-ccd%-{night}-VR' and k.source in ('mpchecker', 'synthetic')
        and x.mean_sep_arcsec < 1 order by x.mean_sep_arcsec""").fetchall()
    out = {}
    for src, mpc_id, syn_id, desig, orbit, comp, cat_mag, med_mag, run, num, sep in rows:
        key = (src, mpc_id if src == "mpchecker" else syn_id)
        if key[1] is None or key in out:
            continue  # best (closest) match per object
        out[key] = dict(night=night, field=field, source=src, object_id=key[1],
                        name=desig if src == "mpchecker" else f"synthetic {orbit} {comp}",
                        cat_mag=cat_mag, mag=med_mag if med_mag is not None else cat_mag, run_id=run, result_num=num)
    return list(out.values())


def positions(dd, obj, exps):
    """(mjd_utc, ra, dec) at the night's exposures where the object is on a detector; one row per exposure."""
    if obj["source"] == "mpchecker":
        q = "select exposure_id, ra, dec from mpchecker_ephemeris where object_id = ? and detector_exposure_id is not null"
    else:
        q = ("select exposure_id, ra, dec from synthetic_object_ephemeris where synthetic_object_id = ? "
             "and detector_exposure_id is not null")
    got = {}
    for eid, ra, dec in dd.execute(q, (obj["object_id"],)):
        if eid in exps and eid not in got:
            got[eid] = (exps[eid], ra, dec)
    return np.array(sorted(got.values())) if got else np.zeros((0, 3))


def build(sig, pos):
    n = len(pos)
    return ShortArc(Time(pos[:, 0], format="mjd", scale="utc"), pos[:, 1], pos[:, 2], np.full(n, sig), np.full(n, sig))


def truth(task):
    """Noise-free 2-body fit of one object's ephemeris."""
    obj, pos = task
    sa = build(0.001, pos)
    p, _ = sa.fit()
    rms_mas = np.sqrt(np.mean(sa.resid(p) ** 2)) * 1.0  # residuals in units of 0.001" = mas
    r, v = heliocentric_state(sa, p)
    a, e, i = elements(r, v)
    O, VO, S, VS = frame(sa)
    phi, beta, _ = geometry(p, O, S)
    t = Time(pos[:, 0], format="mjd", scale="utc")
    lst = t.sidereal_time("apparent", longitude=CTIO.lon)
    H = Longitude(lst - Longitude(np.degrees(sa.ra_c) * u.deg), wrap_angle=180 * u.deg).hour
    return dict(obj, n=len(pos), span_h=(pos[-1, 0] - pos[0, 0]) * 24, t0=sa.t0, D=p[2], Ddot=p[5],
                rate=np.degrees(np.hypot(p[3], p[4])), axis=np.degrees(np.arctan2(p[4], p[3])) % 180,
                H0=0.5 * (H[0] + H[-1]), dec=np.degrees(sa.dec_c), phi=phi, beta=beta, R=np.linalg.norm(r),
                a=a, e=e, i=i, rms_mas=rms_mas)


def sigma_model(row):
    """Per-axis per-exposure error (arcsec) from magnitude and trailing; see the module docstring."""
    snr = 5 * 10 ** (-0.4 * (float(row["mag"]) - M5))
    if row["source"] == "synthetic":
        k = K_SYN
    else:
        trail = float(row["rate"]) * 3600 / 86400 * EXPTIME_S  # arcsec per exposure (rate in deg/day)
        k = max(K_SYN, 0.3 + 0.75 * trail)
    return k / snr, snr


def analyze(task):
    row, pos, seed = task
    sig, snr = sigma_model(row)
    sa0 = build(0.001, pos)
    p, _ = sa0.fit()  # noise-free truth again (same as the objects stage)
    D = p[2]
    sk1 = sigma_k(build(1.0, pos), p)  # sigma(1/D) for 1" errors
    n = len(pos)
    s_eff = 1 / (sk1 * np.sqrt(n))
    sk = sk1 * sig
    # noisy realizations through the full fit (several starting distances, as for real data)
    rng = np.random.default_rng(seed)
    fits = []
    for _ in range(N_NOISY):
        cosd = np.cos(np.radians(pos[:, 2]))
        noisy = np.column_stack([pos[:, 0], pos[:, 1] + rng.normal(0, sig, n) / 3600 / cosd,
                                 pos[:, 2] + rng.normal(0, sig, n) / 3600])
        try:
            q, cq = build(sig, noisy).fit()
            fits.append((q[2], np.sqrt(cq[2, 2])))
        except Exception:  # noqa: BLE001  (no positive-distance solution)
            fits.append((np.nan, np.nan))
    fits = np.array(fits)
    good = np.isfinite(fits[:, 0])
    pull = (fits[good, 0] - D) / fits[good, 1]
    # circular-orbit method on the noise-free rates
    O, VO, S, VS = frame(sa0)
    sol = circular(p, O, VO, S, VS)
    if sol:
        c = min(sol, key=lambda s: s["i"])
        R_app = c["R"]
        D_circ, i_circ = c["Delta"], c["i"]
        D_deb = delta_at_R(p, O, S, R_app * (1.16 - 0.03 * R_app))
    else:
        D_circ = i_circ = D_deb = np.nan
    return dict(row, sigma=sig, snr=snr, S_eff=s_eff, sig_invD=sk, frac_err=D * sk, signif=1 / (D * sk),
                frac_err_floor=D * sk1 * np.hypot(sig, 0.05),
                noisy_ok=int(good.sum()), noisy_median_D=np.nanmedian(fits[:, 0]) if good.any() else np.nan,
                noisy_frac_rms=np.sqrt(np.mean(((fits[good, 0] - D) / D) ** 2)) if good.any() else np.nan,
                noisy_pull_rms=np.sqrt(np.mean(pull ** 2)) if good.any() else np.nan,
                n_circ_roots=len(sol), D_circ=D_circ, i_circ=i_circ, D_circ_debiased=D_deb)


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, (float, np.floating)) else v) for k, v in r.items()})


def summarize_and_plot(out_png):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = list(csv.DictReader(open(OUT_CSV)))
    A = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    F = {k: A[k].astype(float) for k in ("D", "phi", "span_h", "n", "S_eff", "sigma", "frac_err", "frac_err_floor",
                                         "signif", "noisy_median_D", "noisy_frac_rms", "noisy_pull_rms", "D_circ",
                                         "D_circ_debiased", "e", "axis", "H0", "mag", "rate")}
    D = F["D"]
    err_raw, err_deb = F["D_circ"] / D - 1, F["D_circ_debiased"] / D - 1
    pct = lambda m: 100 * np.mean(m)  # noqa: E731
    fin = lambda x: x[np.isfinite(x)]  # noqa: E731

    def line(label, m):
        er, ed = err_raw[m], err_deb[m]
        return (f"{label:24s} {m.sum():4d} {np.median(F['phi'][m]):+5.1f} {np.median(F['span_h'][m]):4.1f} "
                f"{np.median(F['S_eff'][m]):6.3f} {np.median(F['sigma'][m]):6.3f} | "
                f"{100 * np.median(F['frac_err'][m]):5.1f}% {pct(F['frac_err'][m] < 0.1):4.0f}% "
                f"{pct(F['signif'][m] > 3):4.0f}% | {100 * np.nanmedian(F['noisy_frac_rms'][m]):5.1f}% "
                f"{100 * np.nanmedian(F['noisy_median_D'][m] / D[m] - 1):+5.1f}% {np.nanmedian(F['noisy_pull_rms'][m]):4.2f} | "
                f"{100 * np.nanmedian(np.abs(er)):5.1f}% {pct(np.abs(er) < 0.1):4.0f}% "
                f"{100 * np.nanmedian(np.abs(ed)):5.1f}% {pct(np.abs(ed) < 0.1):4.0f}% {pct(~np.isfinite(er)):3.0f}%")

    hdr = (f"{'':24s} {'N':>4s} {'phi':>5s} {'span':>4s} {'S_eff':>6s} {'sigma':>6s} | {'parallax (Fisher, model sigma)':^22s} | "
           f"{'noisy fits':^20s} | {'circular raw':^11s} {'circular debiased':^11s} {'none':>4s}\n"
           f"{'':24s} {'':4s} {'deg':>5s} {'h':>4s} {'arcsec':>6s} {'arcsec':>6s} | {'med':>6s} {'<10%':>5s} {'>3sig':>5s} | "
           f"{'rms':>6s} {'bias':>6s} {'pull':>4s} | {'med|err|':>6s} {'<10%':>4s} {'med|err|':>6s} {'<10%':>4s}")
    print("Per night (median over objects; parallax error = sigma_D/D at the modelled per-exposure error):")
    print(hdr)
    for night, field in NIGHTS:
        m = A["night"] == night
        print(line(f"{night} {field}", m))
        for src in ("mpchecker", "synthetic"):
            print(line(f"  {src}", m & (A["source"] == src)))
    print(line("all", np.ones(len(D), bool)))
    print("\nBy true distance (all nights):")
    print(hdr)
    for lo, hi in ((0, 1), (1, 2), (2, 3.5), (3.5, 10), (10, 1e9)):
        m = (D >= lo) & (D < hi)
        if m.any():
            print(line(f"D {lo}-{hi if hi < 1e9 else 'inf'} AU", m))
    print("\nBy true eccentricity (D < 10 AU):")
    print(hdr)
    for lo, hi in ((0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 1e9)):
        m = (F["e"] >= lo) & (F["e"] < hi) & (D < 10)
        if m.any():
            print(line(f"e {lo}-{hi if hi < 1e9 else 'up'}", m))

    print("\nParallax with and without a 0.05\" per-exposure floor added in quadrature, vs the circular method (D < 10 AU):")
    print(f"{'':24s} {'N':>4s} | {'parallax':^13s} | {'+0.05 arcsec floor':^13s} | {'circular deb.':^13s}")
    print(f"{'':24s} {'':4s} | {'med':>6s} {'<10%':>5s} | {'med':>6s} {'<10%':>5s} | {'med':>6s} {'<10%':>5s}")
    ef, ff = F["frac_err"], F["frac_err_floor"]
    for night, field in NIGHTS + [("all", "")]:
        for src in ("mpchecker", "synthetic"):
            m = (A["source"] == src) & (D < 10) & ((A["night"] == night) | (night == "all"))
            ed = np.abs(err_deb[m])
            print(f"{night + ' ' + field + ' ' + src:24s} {m.sum():4d} | {100 * np.median(ef[m]):5.1f}% {pct(ef[m] < 0.1):4.0f}% | "
                  f"{100 * np.median(ff[m]):5.1f}% {pct(ff[m] < 0.1):4.0f}% | {100 * np.nanmedian(ed):5.1f}% {pct(ed < 0.1):4.0f}%")

    # ---- figure ----
    C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
    text, grid = "#3a3a3a", "#ececec"
    fig, ax = plt.subplots(2, 2, figsize=(14, 11), constrained_layout=True)
    ax = ax.ravel()
    for (night, field), c in zip(NIGHTS, C):
        m = A["night"] == night
        phi = np.median(F["phi"][m])
        lab = f"{night} {field} (φ {phi:+.0f}°, {np.median(F['span_h'][m]):.1f} h)"
        kw = dict(s=9, color=c, alpha=0.7, lw=0, label=lab)
        ax[0].scatter(D[m], F["frac_err"][m], **kw)
        ax[1].scatter(D[m], np.abs(err_deb[m]), **kw)
        ax[2].scatter(F["e"][m], err_deb[m], **kw)
        ax[3].scatter(F["axis"][m], F["S_eff"][m], **kw)
    for a in ax[:2]:
        a.set(xscale="log", yscale="log", xlim=(0.1, 60), ylim=(3e-4, 30), xlabel="true distance Δ (AU)")
        a.axhline(0.1, color="#8a8a8a", lw=1, ls=(0, (6, 3)))
        a.text(55, 0.115, "10%", color=text, fontsize=9, ha="right")
    ax[0].set(ylabel="fractional error |ΔD| / D")
    ax[0].set_title("(a) diurnal parallax: expected error σ_D / D\n(Fisher, at the modelled per-exposure error)",
                    fontsize=11, color=text)
    ax[1].set_title("(b) circular-orbit method (Ivezić et al. 2001, debiased):\nactual error |Δ_circ / Δ − 1|",
                    fontsize=11, color=text)
    ax[2].set(xlim=(0, 0.5), ylim=(-1, 1.5), xlabel="true eccentricity e", ylabel="Δ_circ / Δ − 1 (debiased)")
    ax[2].axhline(0, color="#8a8a8a", lw=1)
    ax[2].set_title("(c) circular-method error vs eccentricity (Δ < 10 AU shown; e > 0.5 off scale)", fontsize=11,
                    color=text)
    ax[3].set(yscale="log", xlim=(0, 180), xticks=range(0, 181, 30), xlabel="axis of motion (degrees from east toward north, mod 180)",
              ylabel="usable curvature S_eff at 1 AU (arcsec rms)")
    ax[3].set_title("(d) geometry: S_eff vs direction of motion, per night", fontsize=11, color=text)
    for a in ax:
        a.grid(color=grid, lw=0.6, which="both")
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    h, lab = ax[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="outside lower center", ncol=5, frameon=False, fontsize=9, markerscale=2.5)
    fig.suptitle(f"Single-night distances for {len(D)} crossmatched mpchecker and synthetic objects, from deep-db "
                 f"ephemerides (no re-measurement)", fontsize=12, color=text)
    fig.savefig(out_png, dpi=150)
    print("\nwrote", out_png)


def load_positions(rows):
    dd = ro(DEEP_DB)
    exps = {nf: night_exposures(dd, *nf) for nf in NIGHTS}
    return [positions(dd, r, exps[(r["night"], r["field"])]) for r in rows]


if __name__ == "__main__":
    stage = sys.argv[1]
    procs = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    if stage == "objects":
        rdb, dd = ro(RESULTS_DB, immutable=True), ro(DEEP_DB)
        tasks = []
        for night, field in NIGHTS:
            exps = night_exposures(dd, night, field)
            objs = matched_objects(rdb, night, field)
            kept = 0
            for o in objs:
                pos = positions(dd, o, exps)
                if len(pos) >= 20 and (pos[-1, 0] - pos[0, 0]) * 24 >= 1.0:
                    tasks.append((o, pos))
                    kept += 1
            print(f"{night} {field}: {len(exps)} exposures, {len(objs)} matched objects, {kept} with >= 20 "
                  f"on-chip exposures over >= 1 h", flush=True)
        with Pool(procs) as pool:
            rows = pool.map(truth, tasks, chunksize=4)
        write(OBJ_CSV, rows)
        bad = [r for r in rows if r["rms_mas"] > 1]
        print(f"wrote {OBJ_CSV}: {len(rows)} objects; {len(bad)} with truth-fit rms > 1 mas")
    elif stage == "analyze":
        rows = list(csv.DictReader(open(OBJ_CSV)))
        pos = load_positions(rows)
        with Pool(procs) as pool:
            out = pool.map(analyze, [(r, p, k) for k, (r, p) in enumerate(zip(rows, pos))], chunksize=4)
        write(OUT_CSV, out)
        print(f"wrote {OUT_CSV}: {len(out)} objects")
    elif stage == "plot":
        summarize_and_plot(sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "ephemeris_survey.png"))
