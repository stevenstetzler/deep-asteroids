"""
Export vetted results to the MPC's ADES format (PSV), four observations per result (#51).

A result's tracklet is a straight line on the sky, so instead of submitting every gathered point we
submit that line sampled at four times: the first and last time of the *observing sequence* -- the
min/max time of the gathered points within ``MAX_RESIDUAL_ARCSEC`` (1") of the tracklet -- and two more
equally spaced between them. Times are converted TAI -> UTC for ``obsTime``.

Uncertainties are **not** estimated yet (#46): ``rmsRA`` (the *random component of the RA cos(Dec) 1 sigma
uncertainty, in arcseconds*) and ``rmsDec`` are written as the literal ``NULL``, which fails ADES validation,
so nothing can be submitted before #46 fills them in. They are optional in the ADES schema, so
``omit_rms=True`` drops the columns -- that *does* validate, so use it only to check the rest of the file.

TODO: the header's ``observers`` block is omitted (it is optional in the schema). It needs the observers'
names from the observing proposal; pass them as ``observers`` once we have them.

Identification and guardrails, from the cross-match (``crossmatch``; needs it already run):

* a result that matches an ``mpchecker`` ephemeris within ``KNOWN_RADIUS_ARCSEC`` gets that object's
  ``permID`` / ``provID``; if it matches *different* objects it is skipped as ambiguous;
* a result that matches an existing MPC tracklet (``mpc_linked``/``mpc_observation``) within
  ``SUBMITTED_RADIUS_ARCSEC`` has already been submitted and is skipped, never re-exported.
"""
from dataclasses import dataclass, field

import numpy as np
from find_asteroids.models import Gathered, Result, Search, Tracklet
from sqlalchemy import select

from deep_asteroids.crossmatch.classify import Thresholds
from deep_asteroids.crossmatch.statistics import MAX_RESIDUAL_ARCSEC
from deep_asteroids.database.crossmatch import CrossmatchCandidate
from deep_asteroids.database.tracklets import KnownTracklet
from deep_asteroids.ingest.fit import sep_arcsec, tai_to_utc_isot
from deep_asteroids.publish.vetting import current_statuses

N_POINTS = 4
STATION = "W84"  # CTIO, Blanco/DECam
AST_CAT = "Gaia3"
PHOT_CAT = "PS1_DR1"  # our catalog is dated 2017
BAND = "r"  # the photometric band the magnitude is calibrated to (via PS1)
FLTR = "VR"  # the filter actually used
TELESCOPE_NAME = "NSF Víctor M. Blanco 4-meter Telescope"
SUBMITTER_NAME = "Steven Stetzler"
SUBMITTER_INSTITUTION = "Jet Propulsion Laboratory, California Institute of Technology"
MEASURER_NAME = "S. Stetzler"
ASTROMETRY_SOFTWARE = "LSST Science Pipelines"
MODE = "CCD"
PLACEHOLDER = "NULL"  # not a number: fails ADES validation by design (see module docstring)
# the same radii `classify` uses to call a result known / already submitted
KNOWN_RADIUS_ARCSEC = Thresholds.known_radius_arcsec
SUBMITTED_RADIUS_ARCSEC = Thresholds.submitted_radius_arcsec
MPC_TRACKLET_SOURCES = ("mpc_linked", "mpc_observation")
COLUMNS = ("permID", "provID", "trkSub", "mode", "stn", "obsTime", "ra", "dec", "rmsRA", "rmsDec", "astCat", "mag", "rmsMag",
           "band", "fltr", "photCat")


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
    """The 8-character ADES ``trkSub`` for a result: ``D`` + its database id in base 36, zero-padded.

    TODO: this is a placeholder. We will want ``trkSub`` to be a custom, meaningful string -- likely a
    combination of the night / field / CCD number and perhaps the tracklet's ra/dec/vra/vdec at tmin --
    rather than a database id, so a submission can be traced back (and stays stable) without this database.
    From the ADES spec:

        trkSub  String  Observer-assigned tracklet identifier, unique within submission batch. Typically
        the same as observer-assigned temporary designation currently employed for the MPC1992 format.
        Observers are encouraged to use values with eight or fewer alphanumeric characters. See Note 1.
        Mandatory for observer submission if neither permID nor provID are filled. Can also be used by
        observers to distinguish individual tracklets among observations with the same designation
        (permID or provID) in a given batch. Not altered by the MPC.

    So it must be unique within a batch and should fit in 8 alphanumeric characters (the constraint to
    design the custom string around). ``trkSub`` is always filled here, even when ``permID``/``provID`` are."""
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
    perm_id: str | None = None
    prov_id: str | None = None


@dataclass
class ExportSummary:
    exported: list = field(default_factory=list)
    skipped: list = field(default_factory=list)  # (run_id, result_num, reason)

    def format(self):
        lines = [f"ades: {len(self.exported)} result(s) exported, {len(self.skipped)} skipped"]
        lines += [f"  skipped {run_id}/{num}: {why}" for run_id, num, why in self.skipped]
        return "\n".join(lines)


def identify(session, result_id, known_radius=KNOWN_RADIUS_ARCSEC, submitted_radius=SUBMITTED_RADIUS_ARCSEC):
    """What the cross-match says about a result: ``(perm_id, prov_id, problem)``. ``problem`` is ``None`` or
    why the result must not be exported (already submitted to the MPC, or matching several known objects)."""
    q = (select(KnownTracklet.source, KnownTracklet.trkid, KnownTracklet.permid, KnownTracklet.provid,
                CrossmatchCandidate.mean_sep_arcsec)
         .join(CrossmatchCandidate, CrossmatchCandidate.known_tracklet_id == KnownTracklet.id)
         .where(CrossmatchCandidate.result_id == result_id).order_by(CrossmatchCandidate.mean_sep_arcsec))
    submitted, known = [], {}
    for source, trkid, permid, provid, sep in session.execute(q):
        if source in MPC_TRACKLET_SOURCES and sep < submitted_radius:
            submitted.append(trkid or source)
        elif source == "mpchecker" and sep < known_radius and (permid or provid):
            known.setdefault((permid, provid), sep)
    if submitted:
        return None, None, f"matches existing MPC tracklet(s) {sorted(set(submitted))} (already submitted)"
    if len(known) > 1:
        return None, None, f"matches several known objects {sorted(known)} (ambiguous)"
    if known:
        (permid, provid), = known
        return permid, provid, None
    return None, None, None


def collect(session, run_ids, include_cleared=False, n=N_POINTS, result_nums=None, any_status=False):
    """The exportable results of ``run_ids`` (every result with the right label), as an ``ExportSummary``.

    ``result_nums`` restricts to those results. ``any_status`` ignores the labels altogether -- for examples
    and review only (the file cannot validate before #46 anyway)."""
    summary = ExportSummary()
    wanted = {"vetted", "cleared"} if include_cleared else {"vetted"}
    q = (select(Result.id, Search.run_id, Result.result_num, Tracklet.vra, Tracklet.vdec, Tracklet.ra_0,
                Tracklet.dec_0)
         .join(Search, Search.id == Result.search_id).join(Tracklet, Tracklet.result_id == Result.id)
         .where(Search.run_id.in_(list(run_ids))).order_by(Search.run_id, Result.result_num))
    if result_nums:
        q = q.where(Result.result_num.in_(list(result_nums)))
    rows = session.execute(q).all()
    status = {} if any_status else current_statuses(session, [r[0] for r in rows])  # any_status needs no labels table
    for rid, run_id, num, *tracklet in rows:
        if not any_status and status.get(rid) not in wanted:
            continue
        perm_id, prov_id, problem = identify(session, rid)
        if problem:
            summary.skipped.append((run_id, num, problem))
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
        summary.exported.append(ExportedResult(rid, run_id, num, track_id(rid), t, ra, dec, mag, perm_id, prov_id))
    return summary


def format_psv(results, submitter=SUBMITTER_NAME, institution=SUBMITTER_INSTITUTION, measurer=MEASURER_NAME,
               observers=(), omit_rms=False):
    """The ADES PSV text for ``results`` (``ExportedResult`` list)."""
    columns = [c for c in COLUMNS if not (omit_rms and c in ("rmsRA", "rmsDec"))]
    lines = [
        "# version=2022", "# observatory", f"! mpcCode {STATION}",
        "# submitter", f"! name {submitter}", f"! institution {institution}",
    ]
    if observers:  # optional in the schema; TODO: names from the proposal
        lines += ["# observers"] + [f"! name {o}" for o in observers]
    lines += [
        "# measurers", f"! name {measurer}",
        "# telescope", f"! name {TELESCOPE_NAME}", "! design Reflector", "! aperture 4.0", "! detector CCD",
        "# software", f"! astrometry {ASTROMETRY_SOFTWARE}",
        "|".join(columns),
    ]
    for r in results:
        for obs_time, ra, dec in zip(tai_to_utc_isot(r.t), r.ra, r.dec):
            mag = "" if r.mag is None else f"{r.mag:.2f}"
            row = {
                "permID": r.perm_id or "", "provID": r.prov_id or "", "trkSub": r.trk_sub, "mode": MODE,
                "stn": STATION, "obsTime": obs_time + "Z", "ra": f"{ra:.7f}", "dec": f"{dec:.7f}",
                "rmsRA": PLACEHOLDER, "rmsDec": PLACEHOLDER, "astCat": AST_CAT, "mag": mag, "rmsMag": "",
                "band": BAND if mag else "", "fltr": FLTR if mag else "", "photCat": PHOT_CAT if mag else ""}
            lines.append("|".join(row[c] for c in columns))
    return "\n".join(lines) + "\n"


def write_files(summary, output, **header):
    """Write ``output`` (the PSV, UTF-8; ``header`` is ``format_psv``'s keywords) and ``<output>.map.csv``
    (``trkSub`` -> run_id/result_num/result_id)."""
    with open(output, "w", encoding="utf-8") as f:
        f.write(format_psv(summary.exported, **header))
    with open(output + ".map.csv", "w") as f:
        f.write("trkSub,run_id,result_num,result_id\n")
        for r in summary.exported:
            f.write(f"{r.trk_sub},{r.run_id},{r.result_num},{r.result_id}\n")
