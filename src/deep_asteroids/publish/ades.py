"""
Export vetted results to the MPC's ADES format (PSV), four observations per result (#51).

A result's tracklet is a straight line on the sky, so instead of submitting every gathered point we
submit that line sampled at four times: the first and last time of the *observing sequence* -- the
min/max time of the gathered points within ``MAX_RESIDUAL_ARCSEC`` (1") of the tracklet -- and two more
equally spaced between them. Times are converted TAI -> UTC for ``obsTime``.

Uncertainties are **not** estimated yet (#46): ``rmsRA``/``rmsDec`` are written as the literal
``NULL``, which fails ADES validation, so nothing can be submitted before #46 fills them in.
The same goes for the submitter/observer/measurer names in the header until given on the CLI.
"""
from dataclasses import dataclass, field

import numpy as np
from find_asteroids.models import Gathered, Result, Search, Tracklet
from sqlalchemy import select

from deep_asteroids.crossmatch.statistics import MAX_RESIDUAL_ARCSEC
from deep_asteroids.ingest.fit import sep_arcsec, tai_to_utc_isot
from deep_asteroids.publish.vetting import current_statuses

N_POINTS = 4
STATION = "W84"  # CTIO, Blanco/DECam
AST_CAT = "Gaia3"
PHOT_CAT = "PS1_DR2"
BAND = "r"
MODE = "CCD"
PLACEHOLDER = "NULL"  # not a number: fails ADES validation by design (see module docstring)
COLUMNS = ("trkSub", "mode", "stn", "obsTime", "ra", "dec", "rmsRA", "rmsDec", "astCat", "mag", "rmsMag",
           "band", "photCat")


def track_positions(vra, vdec, ra_0, dec_0, t):
    """``(ra, dec)`` in degrees of a find-asteroids tracklet (MJD-0 convention) at times ``t`` (TAI MJD)."""
    t = np.asarray(t, dtype=float)
    return (ra_0 + vra * t) % 360.0, dec_0 + vdec * t


def observing_sequence(tracklet, gathered):
    """``(t_start, t_stop, n_inliers, median_mag)`` of ``gathered`` -- ``(time, ra, dec, mag)`` arrays --
    counting only points within ``MAX_RESIDUAL_ARCSEC`` of ``tracklet`` (``vra, vdec, ra_0, dec_0``)
    at their own time. ``t_start``/``t_stop`` are ``None`` when fewer than two distinct times qualify;
    ``median_mag`` is ``None`` when no inlier has a magnitude."""
    time, ra, dec, mag = (np.asarray(a, dtype=float) for a in gathered)
    if not len(time):
        return None, None, 0, None
    ra_p, dec_p = track_positions(*tracklet, time)
    inlier = sep_arcsec(ra, dec, ra_p, dec_p) <= MAX_RESIDUAL_ARCSEC
    t, m = time[inlier], mag[inlier]
    m = m[~np.isnan(m)]
    median_mag = float(np.median(m)) if len(m) else None
    if len(np.unique(t)) < 2:
        return None, None, int(inlier.sum()), median_mag
    return float(t.min()), float(t.max()), int(inlier.sum()), median_mag


def interpolate(tracklet, t_start, t_stop, n=N_POINTS):
    """``(t, ra, dec)``: the tracklet at ``n`` equally spaced times from ``t_start`` to ``t_stop`` inclusive."""
    t = np.linspace(t_start, t_stop, n)
    ra, dec = track_positions(*tracklet, t)
    return t, ra, dec


def track_id(result_id):
    """The 8-character ADES ``trkSub`` for a result: ``D`` + its database id in base 36, zero-padded."""
    digits, n = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ", int(result_id)
    s = ""
    while n:
        n, r = divmod(n, 36)
        s = digits[r] + s
    return "D" + s.rjust(7, "0")


@dataclass
class ExportedResult:
    result_id: int
    run_id: str
    result_num: int
    trk_sub: str
    t: np.ndarray
    ra: np.ndarray
    dec: np.ndarray
    mag: float | None


@dataclass
class ExportSummary:
    exported: list = field(default_factory=list)
    skipped: list = field(default_factory=list)  # (run_id, result_num, reason)

    def format(self):
        lines = [f"ades: {len(self.exported)} result(s) exported, {len(self.skipped)} skipped"]
        lines += [f"  skipped {run_id}/{num}: {why}" for run_id, num, why in self.skipped]
        return "\n".join(lines)


def collect(session, run_ids, include_cleared=False, n=N_POINTS):
    """The exportable results of ``run_ids`` (every result with the right label), as an ``ExportSummary``."""
    summary = ExportSummary()
    wanted = {"vetted", "cleared"} if include_cleared else {"vetted"}
    q = (select(Result.id, Search.run_id, Result.result_num, Tracklet.vra, Tracklet.vdec, Tracklet.ra_0,
                Tracklet.dec_0)
         .join(Search, Search.id == Result.search_id).join(Tracklet, Tracklet.result_id == Result.id)
         .where(Search.run_id.in_(list(run_ids))).order_by(Search.run_id, Result.result_num))
    rows = session.execute(q).all()
    status = current_statuses(session, [r[0] for r in rows])
    for rid, run_id, num, *tracklet in rows:
        if status.get(rid) not in wanted:
            continue
        g = session.execute(select(Gathered.time, Gathered.ra, Gathered.dec, Gathered.mag)
                            .where(Gathered.result_id == rid)).all()
        gathered = [[p[i] if p[i] is not None else np.nan for p in g] for i in range(4)]
        t0, t1, n_in, mag = observing_sequence(tracklet, gathered)
        if t0 is None:
            summary.skipped.append((run_id, num, f"observing sequence needs >= 2 distinct times within "
                                                  f"{MAX_RESIDUAL_ARCSEC}\" of the tracklet ({n_in} point(s) qualify)"))
            continue
        t, ra, dec = interpolate(tracklet, t0, t1, n)
        summary.exported.append(ExportedResult(rid, run_id, num, track_id(rid), t, ra, dec, mag))
    return summary


def format_psv(results, submitter=PLACEHOLDER, observer=PLACEHOLDER, measurer=PLACEHOLDER):
    """The ADES PSV text for ``results`` (``ExportedResult`` list)."""
    lines = [
        "# version=2017", "# observatory", f"! mpcCode {STATION}",
        "# submitter", f"! name {submitter}",
        "# observers", f"! name {observer}",
        "# measurers", f"! name {measurer}",
        "# telescope", "! design Reflector", "! aperture 4.0", "! detector CCD",
        "|".join(COLUMNS),
    ]
    for r in results:
        for obs_time, ra, dec in zip(tai_to_utc_isot(r.t), r.ra, r.dec):
            mag = "" if r.mag is None else f"{r.mag:.2f}"
            lines.append("|".join([
                r.trk_sub, MODE, STATION, obs_time + "Z", f"{ra:.7f}", f"{dec:.7f}", PLACEHOLDER, PLACEHOLDER,
                AST_CAT, mag, "", BAND if mag else "", PHOT_CAT if mag else ""]))
    return "\n".join(lines) + "\n"
