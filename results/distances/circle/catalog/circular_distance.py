"""Circular-orbit distances for every putative-real VR tracklet, and their error from matched known objects.

No re-measurement: everything comes from the results database (each result's fitted linear tracklet) and, for
the truth, from deep-db's ephemerides.

**Sample.** Authoritative results (one per `dedup` cluster) of band='VR' searches that pass the putative-real
cuts of `crossmatch/classify.py`: sigma_v = hypot(sigma_vra, sigma_vdec) < 0.00025 deg/day and a speed strictly
inside the search's velocity range.

**Distance** (Ivezic et al. 2001, AJ 122, 2749, App. A-B, after Jedicke 1996). From a position and two angular
rates alone, the distance Delta along the line of sight at which some radial velocity makes the heliocentric
velocity exactly circular (v perpendicular to r, |v|^2 = GM/R). There are usually two or three roots. Of those
with inclination < 40 deg (all, if none), the one whose heliocentric distance is nearest 2.7 AU is kept: a
main-belt prior. Within 30 deg of opposition this is the same root as Ivezic et al.'s lowest inclination; at
30-40 deg it is far better (root_choice.py: it picks the root nearest the truth almost as often as an oracle).
All roots are kept in `roots` (Delta:R:i;...). Raw (`D_circ`) and with their App. B debias, R_best = R_app (1.16 - 0.03 R_app),
applied for R_app <= 5 AU where it was calibrated (`D_circ_debiased`).

The tracklet is a straight line in (RA, Dec) over the night, so its rates are the least-squares slope of the
apparent motion as seen from CTIO. They therefore include the observer's motion (Earth's orbit and its rotation,
~0.4 km/s at CTIO, which is 10-20% of a main-belt rate at 1-2 AU). The observer position and velocity used are
the least-squares line through CTIO's barycentric position at the search's exposure times inside the tracklet's
time span, which is what that slope sees. Position and rates are evaluated at the mean of those times.

**Truth** for results matched (mean separation < 2") to an mpchecker or synthetic object: a noise-free 2-body
fit (shortarc.py, copied from results/distances/parallax in PR #55, where it is validated against JPL Horizons)
to the object's deep-db ephemeris positions at the same exposure times, giving the true distance at the same
mean time, and the true a, e, i.

Usage (inside a Slurm job; uses $SLURM_CPUS_PER_TASK processes):
    python circular_distance.py estimate    # all putative-real VR tracklets -> catalog_distance.csv.gz
    python circular_distance.py truth       # matched mpchecker/synthetic -> truth.csv
    python circular_distance.py calibrate   # error tables (stdout), error_model.csv, catalog_distance_errors.csv.gz,
                                            # circular_distance.png
    python root_choice.py                   # root-selection rules vs truth (stdout)

DEEP_DB overrides the deep-db SQLite path; DEEP_ASTEROIDS_DB the results database (SQLite path)."""
import csv
import gzip
import os
import sqlite3
import sys
from collections import defaultdict
from multiprocessing import Pool

import astropy.units as u
import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shortarc import CTIO, GM_SUN, ShortArc, east_north, elements, heliocentric_state, to_ecliptic, unit  # noqa: E402

iers.conf.auto_download = False
HERE = os.path.dirname(os.path.abspath(__file__))
DEEP_DB = os.environ.get("DEEP_DB", "/gscratch/dirac/stevengs/claude/.cache/deep_db/deep_database.sqlite")
RESULTS_DB = os.environ.get("DEEP_ASTEROIDS_DB",
                            "/mmfs1/gscratch/dirac/stevengs/claude/deep_asteroids_full_survey_ro.sqlite")
SIGMA_V, MATCH_ARCSEC, DEBIAS_MAX_R = 0.00025, 2.0, 5.0
TAI_UTC = 37.0 / 86400  # 2017-2026
CAT_CSV = os.path.join(HERE, "catalog_distance.csv.gz")
TRUTH_CSV = os.path.join(HERE, "truth.csv")
GRID = np.logspace(-2, np.log10(300), 2500)


def ro(path, immutable=False):
    return sqlite3.connect(f"file:{path}?mode=ro" + ("&immutable=1" if immutable else ""), uri=True)


# ---------------------------------------------------------------- circular-orbit solution

def circular(ra, dec, mua, mud, O, VO, S, VS, grid=GRID):
    """All distances Delta (AU) at which a circular heliocentric orbit matches the direction (ra, dec; rad) and the
    angular rates (mua east, mud north; rad/day) seen by an observer at O moving at VO (barycentric, AU, AU/day),
    with the Sun at S moving at VS. Returns a list of (Delta, R, inclination deg)."""
    uu = unit(ra, dec)
    e0, n0 = east_north(ra, dec)
    w = mua * e0 + mud * n0
    vb, ob = VO - VS, O - S

    def state(D):
        D = np.atleast_1d(D)[:, None]
        r = ob + D * uu
        Ddot = -np.sum((vb + D * w) * r, 1) / (r @ uu)
        return r, vb + Ddot[:, None] * uu + D * w

    def f(D):
        r, v = state(D)
        return np.sum(v * v, 1) - GM_SUN / np.linalg.norm(r, axis=1)

    fs = f(grid)
    out = []
    for j in np.nonzero(np.sign(fs[:-1]) != np.sign(fs[1:]))[0]:
        D = brentq(lambda x: f(x)[0], grid[j], grid[j + 1], xtol=1e-12)
        r, v = state(D)
        h = to_ecliptic(np.cross(r[0], v[0]))
        out.append((D, np.linalg.norm(r[0]), np.degrees(np.arccos(h[2] / np.linalg.norm(h)))))
    return out


def delta_at_R(ra, dec, O, S, R):
    """Distance along the line of sight at heliocentric distance R (the far root)."""
    uu = unit(ra, dec)
    b = (O - S) @ uu
    disc = b * b - ((O - S) @ (O - S) - R * R)
    return -b + np.sqrt(disc) if disc >= 0 else np.nan


def geometry(ra, dec, O, S):
    """Angle from opposition in ecliptic longitude (phi), ecliptic latitude (beta), solar elongation; degrees."""
    uu = to_ecliptic(unit(ra, dec))
    anti = to_ecliptic((O - S) / np.linalg.norm(O - S))
    lam, beta = np.degrees(np.arctan2(uu[1], uu[0])), np.degrees(np.arcsin(uu[2]))
    phi = (lam - np.degrees(np.arctan2(anti[1], anti[0])) + 180) % 360 - 180
    return phi, beta, 180 - np.degrees(np.arccos(np.clip(uu @ anti, -1, 1)))


def observer_line(t_tai):
    """CTIO and Sun barycentric positions (AU) at the given TAI MJDs."""
    t = Time(t_tai, format="mjd", scale="tai")
    O = CTIO.get_gcrs(t).cartesian.xyz.to_value(u.au).T + get_body_barycentric("earth", t).xyz.to_value(u.au).T
    S = get_body_barycentric("sun", t).xyz.to_value(u.au).T
    return O, S


def line_fit(t, X, tm):
    """Least-squares line through X(t) (n x 3): value and slope at tm."""
    if len(t) < 2:
        raise ValueError("need two times")
    A = np.column_stack([np.ones_like(t), t - tm])
    c, *_ = np.linalg.lstsq(A, X, rcond=None)
    return c[0], c[1]


def solve(ra_deg, dec_deg, vra, vdec, t, O, S):
    """Circular distance and geometry for a linear tracklet (ra_deg, dec_deg at tm = mean(t); vra = dRA/dt and
    vdec in deg/day) observed at times t (TAI MJD) from positions O, with the Sun at S."""
    tm = t.mean()
    O0, VO = line_fit(t, O, tm)
    S0, VS = line_fit(t, S, tm)
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    mua, mud = np.radians(vra) * np.cos(dec), np.radians(vdec)
    phi, beta, elong = geometry(ra, dec, O0, S0)
    sol = circular(ra, dec, mua, mud, O0, VO, S0, VS)
    out = dict(tm=tm, n_t=len(t), ra=ra_deg, dec=dec_deg, vra=vra, vdec=vdec, phi=phi, beta=beta, elong=elong,
               rate=np.degrees(np.hypot(mua, mud)), n_roots=len(sol),
               roots=";".join(f"{D:.6g}:{R:.6g}:{i:.4g}" for D, R, i in sol), D_circ=np.nan, R_circ=np.nan, i_circ=np.nan, D_circ_debiased=np.nan)
    if sol:
        D, R, i = min([s for s in sol if s[2] < 40] or sol, key=lambda s: abs(np.log(s[1] / 2.7)))
        Dd = delta_at_R(ra, dec, O0, S0, R * (1.16 - 0.03 * R)) if R <= DEBIAS_MAX_R else D
        out.update(D_circ=D, R_circ=R, i_circ=i, D_circ_debiased=Dd)
    return out


# ---------------------------------------------------------------- stage 1: estimate

SAMPLE_SQL = """
select r.id, s.run_id, r.result_num, sd.night, sd.field, sd.id, t.ra_0, t.dec_0, t.vra, t.vdec, t.tmin, t.tmax,
       rs.sigma_v, rs.speed, rs.median_mag, rs.n_gathered
from result r join search s on s.id = r.search_id
join search_definition sd on sd.run_id = s.run_id
join result_statistics rs on rs.result_id = r.id
join tracklet t on t.result_id = r.id
left join result_dedup d on d.result_id = r.id
where coalesce(d.is_authoritative, 1) and sd.band = 'VR'
  and rs.sigma_v < ? and rs.speed > s.velocity_0 and rs.speed < s.velocity_1"""

MATCH_SQL = """
select x.result_id, x.source, x.mean_sep_arcsec, k.id, k.deep_db_mpc_object_id, k.deep_db_synthetic_object_id,
       coalesce(k.provid, k.name, k.permid), k.orbit_id, k.component, k.epoch, k.ra_epoch, k.dec_epoch, k.vra, k.vdec,
       k.t_min, k.t_max
from crossmatch x join known_tracklet k on k.id = x.known_tracklet_id
where x.mean_sep_arcsec < ? and x.source in ('mpchecker', 'synthetic', 'mpc_linked')"""


def load_sample():
    rdb = ro(RESULTS_DB, immutable=True)
    rows = rdb.execute(SAMPLE_SQL, (SIGMA_V,)).fetchall()
    if os.environ.get("ONLY_NIGHT"):  # for testing
        rows = [r for r in rows if str(r[3]) == os.environ["ONLY_NIGHT"]]
    keep = {r[0] for r in rows}
    best = {}  # result -> closest synthetic/mpchecker match
    submitted = set()
    for m in rdb.execute(MATCH_SQL, (MATCH_ARCSEC,)):
        if m[0] not in keep:
            continue
        if m[1] == "mpc_linked":
            submitted.add(m[0])
        elif m[0] not in best or m[2] < best[m[0]][2]:
            best[m[0]] = m
    exps = defaultdict(list)  # search_definition -> (deep-db exposure id, UTC midpoint)
    for sid, eid, mjd in rdb.execute("select search_definition_id, deep_db_exposure_id, midpoint_mjd "
                                     "from search_definition_exposure"):
        exps[sid].append((eid, mjd))
    return rows, best, submitted, {k: np.array(sorted(v, key=lambda x: x[1])) for k, v in exps.items()}


def estimate_search(task):
    """All tracklets of one search: the result's own fit, and the matched known object's fit (noise-free rates)."""
    ex, items = task
    t_all = ex[:, 1] + TAI_UTC
    O_all, S_all = observer_line(t_all)
    out = []
    for row, match, sub in items:
        rid, run, num, night, field, sdid, ra_0, dec_0, vra, vdec, tmin, tmax, sv, speed, mag, ng = row
        sel = (t_all >= tmin - 1e-6) & (t_all <= tmax + 1e-6)
        if sel.sum() < 2:
            sel = np.ones_like(t_all, bool)
        t = t_all[sel]
        tm = t.mean()
        rec = dict(result_id=rid, run_id=run, result_num=num, night=night, field=field, sigma_v=sv, speed=speed,
                   mag=mag, n_gathered=ng, tmin=tmin, tmax=tmax, span_h=(t[-1] - t[0]) * 24, submitted=int(sub))
        rec.update(solve((ra_0 + vra * tm) % 360, dec_0 + vdec * tm, vra, vdec, t, O_all[sel], S_all[sel]))
        rec.update(match_source="", match_sep=np.nan, known_tracklet_id="", object_id="", name="",
                   D_circ_known=np.nan, D_circ_debiased_known=np.nan)
        if match is not None:
            (_, src, sep, ktid, mpc_id, syn_id, desig, orbit, comp, ep, ra_ep, dec_ep, kvra, kvdec, kt0, kt1) = match
            rec.update(match_source=src, match_sep=sep, known_tracklet_id=ktid,
                       object_id=mpc_id if src == "mpchecker" else syn_id,
                       name=desig if src == "mpchecker" else f"synthetic {orbit} {comp}")
            if ep is not None:  # the known object's own linear fit to its ephemeris: the same method on exact rates
                kk = sel & (t_all >= kt0 - 1e-6) & (t_all <= kt1 + 1e-6)
                kk = kk if kk.sum() >= 2 else sel
                tk = t_all[kk]
                s = solve((ra_ep + kvra * (tk.mean() - ep)) % 360, dec_ep + kvdec * (tk.mean() - ep), kvra, kvdec,
                          tk, O_all[kk], S_all[kk])
                rec.update(D_circ_known=s["D_circ"], D_circ_debiased_known=s["D_circ_debiased"])
        out.append(rec)
    return out


# ---------------------------------------------------------------- stage 2: truth

def truth_one(task):
    """Noise-free 2-body fit of a matched object's ephemeris at the tracklet's exposures; distance at their mean."""
    rec, eids_mjd = task
    dd = ro(DEEP_DB)
    if rec["match_source"] == "mpchecker":
        q = "select exposure_id, ra, dec from mpchecker_ephemeris where object_id = ?"
    else:
        q = "select exposure_id, ra, dec from synthetic_object_ephemeris where synthetic_object_id = ?"
    want = dict(eids_mjd)
    got = {}
    q += f" and exposure_id in ({','.join('?' * len(want))})"
    for eid, ra, dec in dd.execute(q, (int(rec["object_id"]), *map(int, want))):
        if eid in want and eid not in got and ra is not None:
            got[eid] = (want[eid], ra, dec)
    dd.close()
    base = dict(result_id=rec["result_id"], n_truth=len(got), D_true=np.nan, R_true=np.nan, a_true=np.nan,
                e_true=np.nan, i_true=np.nan, rms_mas=np.nan)
    if len(got) < 5 or len(got) < 0.8 * len(want):
        return base
    pos = np.array(sorted(got.values()))
    sa = ShortArc(Time(pos[:, 0], format="mjd", scale="utc"), pos[:, 1], pos[:, 2],
                  np.full(len(pos), 0.001), np.full(len(pos), 0.001))
    try:
        p, _ = sa.fit()
    except Exception:  # noqa: BLE001
        return base
    r, v = heliocentric_state(sa, p)
    a, e, i = elements(r, v)
    base.update(D_true=p[2], R_true=np.linalg.norm(r), a_true=a, e_true=e, i_true=i,
                rms_mas=np.sqrt(np.mean(sa.resid(p) ** 2)))
    return base


# ---------------------------------------------------------------- io

def write(path, rows):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.7g}" if isinstance(v, (float, np.floating)) else v) for k, v in r.items()})


def read(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        return list(csv.DictReader(f))


if __name__ == "__main__":
    stage = sys.argv[1]
    procs = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    if stage == "estimate":
        rows, best, submitted, exps = load_sample()
        by_search = defaultdict(list)
        for r in rows:
            by_search[r[5]].append((r, best.get(r[0]), r[0] in submitted))
        print(f"{len(rows)} putative-real VR tracklets in {len(by_search)} searches; "
              f"{sum(1 for r in rows if r[0] in best)} matched to mpchecker/synthetic within {MATCH_ARCSEC}\"",
              flush=True)
        with Pool(procs) as pool:
            out = [x for chunk in pool.imap_unordered(estimate_search, [(exps[s], it) for s, it in by_search.items()],
                                                      chunksize=4) for x in chunk]
        out.sort(key=lambda r: r["result_id"])
        write(CAT_CSV, out)
        print(f"wrote {CAT_CSV}: {len(out)} tracklets; {sum(r['n_roots'] == 0 for r in out)} with no circular root")
    elif stage == "truth":
        cat = [r for r in read(CAT_CSV) if r["match_source"] in ("mpchecker", "synthetic")]
        rdb = ro(RESULTS_DB, immutable=True)
        sdid = dict(rdb.execute("select run_id, id from search_definition"))
        exps = defaultdict(list)
        for sid, eid, mjd in rdb.execute("select search_definition_id, deep_db_exposure_id, midpoint_mjd "
                                         "from search_definition_exposure"):
            exps[sid].append((eid, mjd))
        tasks = []
        for r in cat:  # the same exposures the estimate used (see estimate_search)
            ex = exps[sdid[r["run_id"]]]
            t = np.array([m for _, m in ex]) + TAI_UTC
            sel = (t >= float(r["tmin"]) - 1e-6) & (t <= float(r["tmax"]) + 1e-6)
            tasks.append((r, [e for e, k in zip(ex, sel) if k] if sel.sum() >= 2 else ex))
        print(f"{len(tasks)} matched tracklets", flush=True)
        with Pool(procs) as pool:
            out = pool.map(truth_one, tasks, chunksize=8)
        write(TRUTH_CSV, out)
        ok = [o for o in out if np.isfinite(o["D_true"])]
        print(f"wrote {TRUTH_CSV}: {len(ok)} of {len(out)} with a truth fit; "
              f"{sum(o['rms_mas'] > 1 for o in ok)} with rms > 1 mas")
    elif stage == "calibrate":
        from calibrate import calibrate
        calibrate(read(CAT_CSV), read(TRUTH_CSV), HERE)
    else:
        sys.exit(__doc__)
