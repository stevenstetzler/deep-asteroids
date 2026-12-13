"""
Positional uncertainty of results against numbered known objects (#46).

For every ``known_tracklet`` with a ``permid`` (a numbered object -- deep-db's
``mpc_linked``/``mpchecker`` rows carry one when the designation resolves to
a numbered minor planet) that a result matched within ``match_radius_arcsec``
(the stored ``crossmatch`` candidates), compare the known tracklet's
predicted position against each of that result's own ``gathered`` detections
at the detection's own time, keeping only those within
``detection_radius_arcsec``. ``dra_arcsec``/``ddec_arcsec`` are the on-sky
RA/Dec residuals (``dra`` already scaled by cos(dec), so both are directly
comparable and summable in quadrature); ``mag`` is the detection's own
photometry, carried through for the "residual vs. magnitude" plot, where the
object's value is the median over its own kept detections (``results/#46``).
"""
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
from find_asteroids.models import Gathered, Result, Search
from sqlalchemy import String, cast, func, select

from deep_asteroids.database.crossmatch import CrossmatchCandidate
from deep_asteroids.database.search import SearchDefinition, band_clause
from deep_asteroids.database.tracklets import KnownTracklet
from deep_asteroids.ingest.fit import wrap180

DEFAULT_MATCH_RADIUS_ARCSEC = 2.0  # the submitted/known crossmatch radius (#42)
DEFAULT_DETECTION_RADIUS_ARCSEC = 1.0


SOURCES = ("mpchecker", "mpc_linked", "synthetic")
DEFAULT_SOURCE = "mpchecker"  # the real objects' ephemerides; the others are cross-checks


def _object_key():
    """The object's identity: its ``permid`` for a real object, ``'<tno|asteroid>:<orbit_id>'`` for a synthetic one."""
    return func.coalesce(KnownTracklet.permid, KnownTracklet.synthetic_source + ":" + cast(KnownTracklet.orbit_id, String))


def _selection(source):
    """The ``where`` clauses of a ``source``: ``mpchecker`` (the default) is the numbered real objects'
    ephemerides; ``mpc_linked`` the fits to their submitted MPC observations (a different thing -- measured
    astrometry, not an ephemeris -- so kept apart); ``synthetic`` the injected objects' own (single-object,
    ``primary``) ephemerides, the truth, a cross-check for the real objects (the binary-derived
    ``barycenter``/``photocenter``/``companion`` rows are excluded). Also filters on ``crossmatch.source``
    (a copy of ``known_tracklet.source``), which lets SQLite range-scan ``ix_crossmatch_source_mean_sep``
    instead of probing every candidate."""
    if source in ("mpchecker", "mpc_linked"):
        return [KnownTracklet.permid.is_not(None), KnownTracklet.source == source, CrossmatchCandidate.source == source]
    if source == "synthetic":
        return [KnownTracklet.source == "synthetic", KnownTracklet.component == "primary",
                CrossmatchCandidate.source == "synthetic"]
    raise ValueError(f"source must be one of {SOURCES}, not {source!r}")


def _matched(session, columns, nights, run_ids, match_radius_arcsec, band, source):
    """Rows of ``columns`` (the first must be ``CrossmatchCandidate.result_id``) of every crossmatch candidate
    of ``source`` within ``match_radius_arcsec``, ordered by night then result. The run/band restriction is
    applied here on the result ids rather than as an ``IN (subquery)``: SQLite plans that as one probe of
    the crossmatch table per (known tracklet, selected result) pair, which takes minutes for a single night."""
    q = (
        select(*columns).select_from(CrossmatchCandidate)
        .join(KnownTracklet, KnownTracklet.id == CrossmatchCandidate.known_tracklet_id)
        .where(*_selection(source), CrossmatchCandidate.mean_sep_arcsec < match_radius_arcsec)
    )
    if nights:
        q = q.where(KnownTracklet.night.in_(list(nights)))
    rows = session.execute(q.order_by(KnownTracklet.night, CrossmatchCandidate.result_id)).all()
    if run_ids or band is not Ellipsis:
        sub = select(Result.id).join(Search, Search.id == Result.search_id)
        if run_ids:
            sub = sub.where(Search.run_id.in_(list(run_ids)))
        if band is not Ellipsis:
            sub = sub.join(SearchDefinition, SearchDefinition.run_id == Search.run_id).where(band_clause(band))
        keep = set(session.scalars(sub))
        rows = [r for r in rows if r[0] in keep]
    return rows


@dataclass
class ResidualRow:
    known_tracklet_id: int
    result_id: int
    night: int
    permid: str  # object identity: permid, or '<tno|asteroid>:<orbit_id>' for a synthetic object
    time: float  # MJD TAI
    mag: float  # the detection's own photometry; None if the catalog carried none
    dra_arcsec: float  # (observed - predicted) RA, scaled by cos(dec)
    ddec_arcsec: float  # (observed - predicted) Dec


def _pairs(session, nights, run_ids, match_radius_arcsec, band, source=DEFAULT_SOURCE):
    """``[(result_id, known_tracklet_id, night, object, epoch, ra_epoch, dec_epoch, vra, vdec)]`` of
    every crossmatch candidate within ``match_radius_arcsec`` whose known tracklet is of ``source``."""
    return _matched(
        session, (CrossmatchCandidate.result_id, KnownTracklet.id, KnownTracklet.night, _object_key(),
                  KnownTracklet.epoch, KnownTracklet.ra_epoch, KnownTracklet.dec_epoch, KnownTracklet.vra,
                  KnownTracklet.vdec), nights, run_ids, match_radius_arcsec, band, source)


def _gathered_by_result(session, result_ids):
    """``{result_id: [(ra, dec, time, mag)]}`` of ``result_ids``' gathered detections."""
    gathered = {}
    for chunk in range(0, len(result_ids), 500):
        for row in session.execute(
                select(Gathered.result_id, Gathered.ra, Gathered.dec, Gathered.time, Gathered.mag)
                .where(Gathered.result_id.in_(result_ids[chunk:chunk + 500])).order_by(Gathered.result_id)):
            gathered.setdefault(row.result_id, []).append((row.ra, row.dec, row.time, row.mag))
    return gathered


def _residuals(pairs, gathered, detection_radius_arcsec, time_offset_days=0.0):
    """``[(result_id, kt_id, night, permid, dra_arcsec[kept], ddec_arcsec[kept], t[kept], mag[kept])]``,
    one entry per pair with at least one kept detection -- the shared inner loop of
    ``position_residuals`` and ``time_offset_scan``. ``time_offset_days`` shifts the time the known
    tracklet's fit is *evaluated* at (added to each detection's own time), simulating a timing error
    in the known object's ephemeris (#46's timing half)."""
    out = []
    for result_id, kt_id, night, permid, epoch, ra_epoch, dec_epoch, vra, vdec in pairs:
        points = gathered.get(result_id)
        if not points:
            continue
        obs_ra, obs_dec, t, mag = (np.array(v, dtype=float) for v in zip(*points))
        t_eval = t + time_offset_days
        pred_ra = (ra_epoch + vra * (t_eval - epoch)) % 360.0
        pred_dec = dec_epoch + vdec * (t_eval - epoch)
        dra = wrap180(obs_ra - pred_ra) * np.cos(np.radians(pred_dec)) * 3600.0
        ddec = (obs_dec - pred_dec) * 3600.0
        keep = np.hypot(dra, ddec) < detection_radius_arcsec
        if keep.any():
            out.append((result_id, kt_id, night, permid, dra[keep], ddec[keep], t[keep], mag[keep]))
    return out


def position_residuals(session, nights=None, run_ids=None, match_radius_arcsec=DEFAULT_MATCH_RADIUS_ARCSEC,
                       detection_radius_arcsec=DEFAULT_DETECTION_RADIUS_ARCSEC, band=Ellipsis,
                       time_offset_seconds=0.0, source=DEFAULT_SOURCE):
    """``ResidualRow``s of every detection, of every result matched to a numbered known object,
    within ``detection_radius_arcsec`` of that object's predicted position at the detection's time.
    ``time_offset_seconds`` shifts the known tracklet's evaluation time (see ``_residuals``)."""
    pairs = _pairs(session, nights, run_ids, match_radius_arcsec, band, source)
    if not pairs:
        return []
    out = []
    for chunk in range(0, len(pairs), 500):
        batch = pairs[chunk:chunk + 500]
        gathered = _gathered_by_result(session, [p[0] for p in batch])
        for result_id, kt_id, night, permid, dra, ddec, t, mag in _residuals(
                batch, gathered, detection_radius_arcsec, time_offset_seconds / 86400.0):
            for i in range(len(dra)):
                out.append(ResidualRow(
                    known_tracklet_id=kt_id, result_id=result_id, night=night, permid=permid, time=float(t[i]),
                    mag=None if np.isnan(mag[i]) else float(mag[i]), dra_arcsec=float(dra[i]), ddec_arcsec=float(ddec[i])))
    return out


def median_mag_by_object(rows):
    """``{known_tracklet_id: median mag}`` over each object's rows that carry one (``results/#46``'s
    "median magnitude of the gathered detections within 1 arcsec"). An object with none is omitted."""
    by_object = {}
    for r in rows:
        if r.mag is not None:
            by_object.setdefault(r.known_tracklet_id, []).append(r.mag)
    return {kt_id: float(np.median(mags)) for kt_id, mags in by_object.items()}


MAD_TO_SIGMA = 1.4826  # scales a Gaussian's MAD to its sigma


def bin_residuals_by_magnitude(rows, median_mag_by_object, bin_width=0.5, min_n=20):
    """Per-magnitude-bin robust stats of ``dra_arcsec``/``ddec_arcsec``, for ``plot_position_residuals_vs_mag``.

    Fixed-width bins (``completeness.bin_completeness``'s own scheme) over each *object's* median
    magnitude (``median_mag_by_object``; a detection's x-value is its object's, repeated) -- not the
    per-detection one, since that is not what the plot's x-axis is. Within a bin, the median and a
    robust sigma (MAD * 1.4826, resistant to the long tail the 1" detection radius still lets through)
    of its detections' dRA/dDec; a bin with fewer than ``min_n`` detections is dropped rather than
    plotted with a noisy estimate. Returns ``[(lo, hi, n, median_dra, sigma_dra, median_ddec, sigma_ddec)]``."""
    pts = [(median_mag_by_object[r.known_tracklet_id], r.dra_arcsec, r.ddec_arcsec)
           for r in rows if r.known_tracklet_id in median_mag_by_object]
    if not pts:
        return []
    mag, dra, ddec = (np.array(v) for v in zip(*pts))
    lo = np.floor(mag.min() / bin_width) * bin_width
    hi = mag.max() + bin_width
    out = []
    for a in np.arange(lo, hi, bin_width):
        sel = (mag >= a) & (mag < a + bin_width)
        n = int(sel.sum())
        if n >= min_n:
            d, dd = dra[sel], ddec[sel]
            med_d, med_dd = float(np.median(d)), float(np.median(dd))
            sigma_d = float(np.median(np.abs(d - med_d))) * MAD_TO_SIGMA
            sigma_dd = float(np.median(np.abs(dd - med_dd))) * MAD_TO_SIGMA
            out.append((float(a), float(a + bin_width), n, med_d, sigma_d, med_dd, sigma_dd))
    return out


@dataclass
class TimeOffsetRow:
    """Summary of the dRA/dDec distributions at one timing offset (``results/timing_uncertainty.py``, #46)."""
    offset_seconds: float
    n: int
    median_dra_arcsec: float
    std_dra_arcsec: float
    median_ddec_arcsec: float
    std_ddec_arcsec: float


def time_offset_scan(session, offsets_seconds, nights=None, run_ids=None,
                     match_radius_arcsec=DEFAULT_MATCH_RADIUS_ARCSEC,
                     detection_radius_arcsec=DEFAULT_DETECTION_RADIUS_ARCSEC, band=Ellipsis, source=DEFAULT_SOURCE):
    """For each of ``offsets_seconds``, redo the detection-level positional comparison with the known
    tracklet's evaluation time shifted by it, and summarize the kept dRA/dDec as a ``TimeOffsetRow``
    (median and standard deviation, pooling every kept detection at that offset) -- how sensitive the
    astrometric agreement is to a timing error in the known objects' ephemerides (#46).

    The crossmatch pairs and their gathered detections are fetched once and reused across every
    offset (only the comparison itself, ``_residuals``, is redone per offset)."""
    pairs = _pairs(session, nights, run_ids, match_radius_arcsec, band, source)
    if not pairs:
        return []
    gathered = {}
    for chunk in range(0, len(pairs), 500):
        gathered.update(_gathered_by_result(session, [p[0] for p in pairs[chunk:chunk + 500]]))
    out = []
    for offset_s in offsets_seconds:
        dra_all, ddec_all = [], []
        for _result_id, _kt_id, _night, _permid, dra, ddec, _t, _mag in _residuals(
                pairs, gathered, detection_radius_arcsec, float(offset_s) / 86400.0):
            dra_all.append(dra)
            ddec_all.append(ddec)
        dra_all = np.concatenate(dra_all) if dra_all else np.empty(0)
        ddec_all = np.concatenate(ddec_all) if ddec_all else np.empty(0)
        out.append(TimeOffsetRow(
            offset_seconds=float(offset_s), n=len(dra_all),
            median_dra_arcsec=float(np.median(dra_all)) if len(dra_all) else float("nan"),
            std_dra_arcsec=float(dra_all.std()) if len(dra_all) else float("nan"),
            median_ddec_arcsec=float(np.median(ddec_all)) if len(ddec_all) else float("nan"),
            std_ddec_arcsec=float(ddec_all.std()) if len(ddec_all) else float("nan")))
    return out


def zero_crossing(offsets_seconds, medians_arcsec):
    """``(slope, value_at_0, zero_offset)`` of the least-squares line through a time-offset scan's median
    residuals: the slope in arcsec/s, the fitted residual at zero offset (arcsec), and the uniform time shift,
    in seconds, at which the fitted median residual would be zero (NaN for a flat line, |slope| < 1e-12 arcsec/s). A residual that a
    timing error explains has the same ``zero_offset`` in dRA and dDec."""
    x = np.asarray(offsets_seconds, dtype=float)
    y = np.asarray(medians_arcsec, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 2:
        return float("nan"), float("nan"), float("nan")
    slope, intercept = np.polyfit(x[ok], y[ok], 1)
    flat = abs(slope) < 1e-12  # arcsec/s; a numerically flat curve has no crossing
    return float(slope), float(intercept), float("nan") if flat else float(-intercept / slope)


def write_time_offset_csv(rows, out):
    """Writes ``rows`` (``time_offset_scan``'s own return) to ``out`` as a CSV, one row per offset;
    returns ``out``."""
    import csv

    with open(out, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["offset_seconds", "n", "median_dra_arcsec", "std_dra_arcsec",
                         "median_ddec_arcsec", "std_ddec_arcsec"])
        for r in rows:
            writer.writerow([r.offset_seconds, r.n, r.median_dra_arcsec, r.std_dra_arcsec,
                             r.median_ddec_arcsec, r.std_ddec_arcsec])
    return out


def write_residuals_csv(rows, out):
    """Writes ``rows`` (``position_residuals``'s own return) to ``out`` as a CSV, one row per
    detection; returns ``out``."""
    import csv

    with open(out, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["known_tracklet_id", "result_id", "night", "permid", "time", "mag", "dra_arcsec", "ddec_arcsec"])
        for r in rows:
            writer.writerow([r.known_tracklet_id, r.result_id, r.night, r.permid, r.time, r.mag, r.dra_arcsec, r.ddec_arcsec])
    return out


@dataclass
class NightlyOffsetRow:
    """One numbered known object on one night, against the closest matching result's tracklet.

    ``mean_dra_arcsec``/``mean_ddec_arcsec`` are the *signed* offset (result - ephemeris, the
    same convention as ``ResidualRow``'s observed - predicted; dRA scaled by cos dec) averaged over
    the search's exposure times, so they are centred on the systematic offset. ``mean_sep_arcsec``
    is the stored crossmatch's mean great-circle separation over the same times: a magnitude, never
    negative (a scale, not a centre)."""
    known_tracklet_id: int
    result_id: int
    night: int
    permid: str
    n_times: int
    mean_dra_arcsec: float
    mean_ddec_arcsec: float
    mean_sep_arcsec: float


def _tracklet_offsets(session, best):
    """``{result_id: (mean dRA, mean dDec)}`` (arcsec) for ``best``'s ``(result_id, kt_id)`` pairs: the
    result's tracklet minus the known tracklet, both evaluated at the result's search's exposure times
    exactly as the crossmatch did (``match.crossmatch_results``), averaged over those times."""
    from find_asteroids.models import Tracklet

    from deep_asteroids.crossmatch.geometry import exposure_times_tai, positions
    from deep_asteroids.database.search import SearchDefinitionExposure

    known = {k.id: k for k in session.scalars(
        select(KnownTracklet).where(KnownTracklet.id.in_([kt for _r, kt in best])))}
    result_ids = [r for r, _kt in best]
    tracklets, run_of = {}, {}
    for chunk in range(0, len(result_ids), 500):
        ids = result_ids[chunk:chunk + 500]
        for row in session.execute(select(Tracklet.result_id, Tracklet.ra_0, Tracklet.dec_0, Tracklet.vra, Tracklet.vdec)
                                   .where(Tracklet.result_id.in_(ids))):
            tracklets[row.result_id] = row
        for row in session.execute(select(Result.id, Search.run_id).join(Search, Search.id == Result.search_id)
                                   .where(Result.id.in_(ids))):
            run_of[row.id] = row.run_id
    times_by_run = {}
    for run_id in set(run_of.values()):
        mids = session.scalars(
            select(SearchDefinitionExposure.midpoint_mjd).join(
                SearchDefinition, SearchDefinition.id == SearchDefinitionExposure.search_definition_id)
            .where(SearchDefinition.run_id == run_id).distinct()).all()
        times_by_run[run_id] = exposure_times_tai(mids)
    out = {}
    for result_id, kt_id in best:
        t, k = tracklets.get(result_id), known[kt_id]
        if t is None:
            continue
        times = times_by_run[run_of[result_id]]
        r_ra, r_dec = positions([t.ra_0], [t.dec_0], [t.vra], [t.vdec], times)
        k_ra, k_dec = positions([k.ra_epoch - k.vra * k.epoch], [k.dec_epoch - k.vdec * k.epoch], [k.vra], [k.vdec], times)
        dra = wrap180(r_ra - k_ra) * np.cos(np.radians(k_dec)) * 3600.0
        ddec = (r_dec - k_dec) * 3600.0
        out[result_id] = (float(dra.mean()), float(ddec.mean()))
    return out


def nightly_offsets(session, nights=None, run_ids=None, match_radius_arcsec=DEFAULT_MATCH_RADIUS_ARCSEC,
                    band=Ellipsis, source=DEFAULT_SOURCE):
    """``NightlyOffsetRow``s, one per numbered known tracklet (an object on a night), taken from its
    closest crossmatch candidate within ``match_radius_arcsec`` -- the same object often matches
    several results (redetections across CCDs/search cells), which must not count as independent
    measurements. The signed dRA/dDec are recomputed from the two tracklets (the crossmatch table
    stores only separations)."""
    candidates = _matched(
        session, (CrossmatchCandidate.result_id, CrossmatchCandidate.known_tracklet_id, KnownTracklet.night,
                  _object_key().label("permid"), CrossmatchCandidate.n_times, CrossmatchCandidate.mean_sep_arcsec),
        nights, run_ids, match_radius_arcsec, band, source)
    best = {}
    for row in (SimpleNamespace(result_id=r[0], known_tracklet_id=r[1], night=r[2], permid=r[3], n_times=r[4],
                                mean_sep_arcsec=r[5]) for r in candidates):
        if row.known_tracklet_id not in best or row.mean_sep_arcsec < best[row.known_tracklet_id].mean_sep_arcsec:
            best[row.known_tracklet_id] = row
    rows = sorted(best.values(), key=lambda r: (r.night, r.known_tracklet_id))
    offsets = _tracklet_offsets(session, [(r.result_id, r.known_tracklet_id) for r in rows])
    return [NightlyOffsetRow(r.known_tracklet_id, r.result_id, r.night, r.permid, r.n_times,
                             *offsets[r.result_id], r.mean_sep_arcsec)
            for r in rows if r.result_id in offsets]


def per_object(rows, attr):
    """``{permid: [attr per night]}`` from ``nightly_offsets``' rows."""
    by_object = {}
    for r in rows:
        by_object.setdefault(r.permid, []).append(getattr(r, attr))
    return by_object


def percentiles(values, qs=(50.0, 68.27, 95.0), n_boot=200, seed=0):
    """``{q: (percentile, bootstrap standard error)}`` of ``values`` -- the natural summary of a
    magnitude such as a separation, whose mean is not a centre (the containment radii of a Rayleigh
    distribution of scale sigma are 1.18 sigma at 50%, 1.51 sigma at 68.27%, 2.45 sigma at 95%)."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    rng = np.random.default_rng(seed)
    boot = np.array([np.percentile(rng.choice(v, size=len(v), replace=True), qs) for _ in range(n_boot)])
    return {q: (float(np.percentile(v, q)), float(boot[:, i].std(ddof=1))) for i, q in enumerate(qs)}


def summarize(values, clip_sigma=3.0, max_iter=10, n_boot=200, seed=0):
    """Centre and spread of ``values``: mean, median, sigma-clipped mean (iteratively dropping points
    further than ``clip_sigma`` standard deviations from the running mean, the clip's own std),
    the standard deviation of each (plain, and clipped), and the standard error of the mean
    (``std / sqrt(n)``), of the clipped mean (``clipped std / sqrt(n kept)``) and of the median
    (bootstrap standard deviation over ``n_boot`` resamples). The errors treat points as independent."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    n = len(v)
    if n == 0:
        return {k: float("nan") for k in ("n", "mean", "median", "clipped_mean", "std", "clipped_std", "n_clipped",
                                           "se_mean", "se_median", "se_clipped_mean")}
    kept = v
    for _ in range(max_iter):
        m, s = kept.mean(), kept.std()
        new = v[np.abs(v - m) <= clip_sigma * s] if s > 0 else v
        if len(new) == len(kept):
            break
        kept = new
    std = float(v.std(ddof=1)) if n > 1 else float("nan")
    cstd = float(kept.std(ddof=1)) if len(kept) > 1 else float("nan")
    rng = np.random.default_rng(seed)
    boot = np.array([np.median(rng.choice(v, size=n, replace=True)) for _ in range(n_boot)]) if n > 1 else np.array([np.nan])
    return {"n": n, "mean": float(v.mean()), "median": float(np.median(v)), "clipped_mean": float(kept.mean()),
            "std": std, "clipped_std": cstd, "n_clipped": n - len(kept),
            "se_mean": std / np.sqrt(n), "se_median": float(boot.std(ddof=1)) if n > 1 else float("nan"),
            "se_clipped_mean": cstd / np.sqrt(len(kept))}
