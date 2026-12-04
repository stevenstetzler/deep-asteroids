"""
Uncertainty in the centre of the positional-agreement distributions against known objects (#46).

Three measurements, each of dRA, dDec and their separation, summarized as mean / median / sigma-clipped
mean with the standard deviation and standard error of the centre (``uncertainty.summarize``; a separation,
a magnitude, by its median and 68%/95% containment radii, ``uncertainty.percentiles``):

1. **Per detection**: the residuals (observed - predicted) of every detection within the detection radius
   of a matched object's predicted position (`astrometric_uncertainty.py`'s own data). N = detections.
2. **Per object-night**: the offset between the closest matching result's tracklet and the ephemeris
   tracklet, averaged over the search's exposure times, one measurement per object per night it was
   matched. N = object-nights.
3. **Per object**: measurement 2 aggregated over each object's nights (the median over its nights),
   one measurement per object. N = objects.

Writes, into ``--out-dir`` (default ``docs/results/position_uncertainty/<mpchecker|mpc|synthetic>``):
``summary.md``; for each of the three measurements ``{detections,object_night,object}_offsets.png``
(dRA and dDec histograms) and ``..._separation.png``; and ``overview.png`` (all nine histograms).

Usage (compute node; reads the full-survey database, read-only):

    DEEP_ASTEROIDS_DB=sqlite:////path/to/deep_asteroids_full_survey.sqlite \
        python results/position_uncertainty.py --band VR --source mpchecker
"""
import argparse
import inspect
import os
from pathlib import Path

import numpy as np
from sqlalchemy.orm import Session

from deep_asteroids.crossmatch import geometry, match, uncertainty
from deep_asteroids.crossmatch.uncertainty import (
    DEFAULT_DETECTION_RADIUS_ARCSEC,
    DEFAULT_MATCH_RADIUS_ARCSEC,
    DEFAULT_SOURCE,
    SOURCES,
    nightly_offsets,
    per_object,
    percentiles,
    position_residuals,
    summarize,
)
from deep_asteroids.database import get_db
from deep_asteroids.database.search import parse_band
from deep_asteroids.viz import plots

REPO = Path(__file__).resolve().parents[1]
DEFAULT_OUT_ROOT = REPO / "docs" / "results" / "position_uncertainty"

DIRNAMES = {"mpchecker": "mpchecker", "mpc_linked": "mpc", "synthetic": "synthetic"}
DESCRIPTIONS = {
    "mpchecker": "Numbered real objects' mpchecker ephemerides",
    "mpc_linked": "Numbered real objects' fits to their submitted MPC observations (measured astrometry, not an ephemeris)",
    "synthetic": "Synthetic objects' ephemerides (the injected truth; single objects, i.e. `primary` components)",
}
PLOT_LABELS = {"mpchecker": "mpchecker ephemerides", "mpc_linked": "submitted-observation fits (mpc_linked)",
               "synthetic": "synthetic ephemerides"}
# (file stem, plot/table label), one per measurement
LEVELS = (("detections", "per detection"), ("object_night", "per object-night"), ("object", "per object"))

HEADER = ("| quantity | N | mean | median | clipped mean | std | clipped std | SE mean | SE median | SE clipped mean |\n"
          "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
SEP_HEADER = ("| quantity | N | mean | median | 68.27% radius | 95% radius | SE median | SE 68.27% | SE 95% |\n"
              "|---|---:|---:|---:|---:|---:|---:|---:|---:|")


def row(label, values, clip_sigma):
    s = summarize(values, clip_sigma=clip_sigma)
    f = lambda x: f"{x:+.5f}"
    e = lambda x: f"{x:.5f}"
    return (f"| {label} | {s['n']:,} | {f(s['mean'])} | {f(s['median'])} | {f(s['clipped_mean'])} | {e(s['std'])} | "
            f"{e(s['clipped_std'])} | {e(s['se_mean'])} | {e(s['se_median'])} | {e(s['se_clipped_mean'])} |")


def sep_row(label, values):
    """A separation is non-negative, so its mean is not a centre; the median and containment radii are."""
    pc = percentiles(values)
    (med, se_med), (r68, se68), (r95, se95) = pc[50.0], pc[68.27], pc[95.0]
    return (f"| {label} | {len(values):,} | {np.mean(values):.5f} | {med:.5f} | {r68:.5f} | {r95:.5f} | "
            f"{se_med:.5f} | {se68:.5f} | {se95:.5f} |")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--source", choices=SOURCES, default=DEFAULT_SOURCE,
                   help="Which known tracklets to compare against: 'mpchecker' (numbered real objects' ephemerides; "
                        "default), 'mpc_linked' (fits to their submitted observations) or 'synthetic' (the injected "
                        "objects' own ephemerides -- the truth; a cross-check)")
    p.add_argument("--out-dir", type=Path,
                   help=f"Directory for the summary and plots (default {DEFAULT_OUT_ROOT}/<mpchecker|mpc|synthetic>)")
    p.add_argument("--match-radius-arcsec", type=float, default=DEFAULT_MATCH_RADIUS_ARCSEC)
    p.add_argument("--detection-radius-arcsec", type=float, default=DEFAULT_DETECTION_RADIUS_ARCSEC)
    p.add_argument("--clip-sigma", type=float, default=3.0, help="Sigma-clip threshold for the clipped mean")
    p.add_argument("--night", type=int, action="append", help="Only this night (repeatable)")
    p.add_argument("--run-id", action="append", help="Only this search run (repeatable)")
    p.add_argument("--band", default=None, help="Only searches of this band (e.g. VR), '' for legacy; default: all")
    return p.parse_args(argv)


def link(fn, base):
    """A markdown link, relative to the directory ``base``, to ``fn``'s source lines (the line range is read from
    the live code, so the links are right whenever this is regenerated)."""
    lines, start = inspect.getsourcelines(fn)
    path = Path(inspect.getsourcefile(fn)).resolve()
    return f"[`{fn.__name__}`]({os.path.relpath(path, base)}#L{start}-L{start + len(lines) - 1})"


def procedure_lines(args, out_dir):
    """The step-by-step procedure behind the tables and plots above, linked to the code that does each step."""
    L = lambda fn: link(fn, out_dir)
    return [
        "## Procedure",
        "",
        f"Run as `results/position_uncertainty.py --band VR --source {args.source}` against the full-survey database "
        f"(read-only); the entry point is {L(main)}. In order:",
        "",
        "1. **Crossmatch (done beforehand, not by this script).** "
        f"{L(match.crossmatch_results)} evaluates every result's linear tracklet and every known tracklet "
        "(`known_tracklet`: a linear fit per object per night) of the same night at the search's exposure times, and "
        "stores each pair within 30\" mean separation in the `crossmatch` table with its mean great-circle "
        f"separation. Exposure times are deep-db's UTC midpoints converted to TAI ({L(geometry.exposure_times_tai)}); "
        f"positions are `ra_0 + vra * t`, `dec_0 + vdec * t` ({L(geometry.positions)}).",
        f"2. **Select the pairs.** {L(uncertainty._matched)} takes the stored candidates with mean separation below "
        f"{args.match_radius_arcsec:g}\" whose known tracklet is of the requested source ({L(uncertainty._selection)}): "
        "`mpchecker` = numbered objects' ephemerides, `mpc_linked` = fits to their submitted MPC observations, "
        "`synthetic` = injected objects' `primary` ephemerides (binary-derived rows excluded). The band/run "
        "restriction is applied to the result ids in Python. "
        f"An object's identity is its `permid`, or `tno|asteroid:<orbit_id>` for a synthetic ({L(uncertainty._object_key)}).",
        f"3. **Measurement 1, per detection** ({L(uncertainty.position_residuals)}). For each pair, load the result's "
        f"gathered detections ({L(uncertainty._gathered_by_result)}) and evaluate the known tracklet's fit at each "
        f"detection's own time ({L(uncertainty._residuals)}): `dRA = wrap180(ra_obs - ra_pred) * cos(dec_pred)`, "
        f"`dDec = dec_obs - dec_pred`, in arcsec, observed - predicted; the separation is `hypot(dRA, dDec)`. Keep "
        f"detections within {args.detection_radius_arcsec:g}\" of the prediction (so the separation is bounded by it). "
        "N = detections kept.",
        f"4. **Measurement 2, per object-night** ({L(uncertainty.nightly_offsets)}). Of the several results that "
        "can match one known tracklet (redetections across CCDs and search cells), keep the closest, so each "
        "object on each night is one measurement. Recompute its signed offset "
        f"({L(uncertainty._tracklet_offsets)}): evaluate the result's tracklet and the known tracklet at the search's "
        "exposure times, difference them (result - ephemeris; dRA scaled by cos dec), and average over the exposure times. "
        "The separation is the stored crossmatch mean separation (a magnitude, always non-negative). N = object-nights.",
        f"5. **Measurement 3, per object** ({L(uncertainty.per_object)}). Group the object-nights by object identity and "
        "take the median over each object's nights of dRA, dDec and separation. N = objects.",
        f"6. **Summarize a signed quantity** ({L(uncertainty.summarize)}): mean, median, and a clipped mean (iteratively "
        f"drop points beyond {args.clip_sigma:g} sigma of the running mean, up to 10 rounds); sample standard deviation "
        "(ddof=1) of all points and of the kept ones; SE of the mean = std / sqrt(N); SE of the clipped mean = clipped std / "
        "sqrt(N kept); SE of the median = standard deviation of the median over 200 bootstrap resamples. "
        f"Rows are formatted by {L(row)}.",
        f"7. **Summarize a separation** ({L(uncertainty.percentiles)}). Its mean is not a centre (it is non-negative), so "
        "report the median and the 68.27% and 95% containment radii, each with a 200-resample bootstrap standard error "
        f"({L(sep_row)}).",
        f"8. **Plot** ({L(plots.plot_offset_hists)}): for each measurement, one image of the dRA and dDec histograms "
        "(`*_offsets.png`) and one of the separation histogram (`*_separation.png`), then `overview.png` with all nine. "
        "The x-range is the 0.5th-99.5th percentile (separations: 0 to the 99.5th), so the tail doesn't squash the "
        "peak; titles carry the statistics of all values. Signed panels mark the median and clipped mean; separation "
        "panels mark the median and 68%/95% radii (bootstrap of 20 resamples, for the marker positions only).",
        "",
        "Caveats: the standard errors assume independent points. In measurement 1 the detections of one object-night "
        "share a tracklet, so its SEs are optimistic, and the detection radius truncates the distribution (std biased "
        "low, separation percentiles capped); measurements 2 and 3 count independent units. Per-object values mostly "
        "come from a single night.",
        "",
    ]


def main(argv=None):
    args = parse_args(argv)
    out_dir = (args.out_dir or DEFAULT_OUT_ROOT / DIRNAMES[args.source]).resolve()
    kw = dict(source=args.source, nights=args.night, run_ids=args.run_id, match_radius_arcsec=args.match_radius_arcsec,
              band=parse_band(args.band))
    with Session(get_db()) as session:
        det = position_residuals(session, detection_radius_arcsec=args.detection_radius_arcsec, **kw)
        nightly = nightly_offsets(session, **kw)
    if not det or not nightly:
        raise SystemExit("no detections of known objects matched (is the crossmatch done?)")
    c = args.clip_sigma

    dra, ddec = np.array([r.dra_arcsec for r in det]), np.array([r.ddec_arcsec for r in det])
    data = {
        "detections": {"dra": dra, "ddec": ddec, "sep": np.hypot(dra, ddec)},
        "object_night": {"dra": [r.mean_dra_arcsec for r in nightly], "ddec": [r.mean_ddec_arcsec for r in nightly],
                         "sep": [r.mean_sep_arcsec for r in nightly]},
        "object": {k: [np.median(v) for v in per_object(nightly, attr).values()]
                   for k, attr in (("dra", "mean_dra_arcsec"), ("ddec", "mean_ddec_arcsec"),
                                   ("sep", "mean_sep_arcsec"))},
    }
    n_nights = [len(v) for v in per_object(nightly, "night").values()]

    out_dir.mkdir(parents=True, exist_ok=True)
    what = PLOT_LABELS[args.source]
    for stem, label in LEVELS:
        d = data[stem]
        plots.plot_offset_hists([(f"{label}: dRA", d["dra"], True), (f"{label}: dDec", d["ddec"], True)],
                                out_dir / f"{stem}_offsets.png", ncols=2, suptitle=f"{label} vs {what}")
        plots.plot_offset_hists([(f"{label}: separation", d["sep"], False)], out_dir / f"{stem}_separation.png",
                                ncols=1, suptitle=f"{label} vs {what}")
    plots.plot_offset_hists(
        [(f"{label}: {q}", data[stem][k], k != "sep") for stem, label in LEVELS
         for q, k in (("dRA", "dra"), ("dDec", "ddec"), ("separation", "sep"))],
        out_dir / "overview.png", ncols=3, suptitle=f"offsets vs {what} (rows: detection, object-night, object)")
    print(f"wrote plots to {out_dir}")

    def section(heading, stem, intro):
        d = data[stem]
        return [heading, "", intro, "", f"![dRA, dDec]({stem}_offsets.png)", "", f"![separation]({stem}_separation.png)", "",
                "Signed offset -- the centre:", "", HEADER, row("dRA", d["dra"], c), row("dDec", d["ddec"], c), "",
                "Separation, `hypot(dRA, dDec)`. Non-negative, so its mean is biased high by the scatter even with zero "
                "offset (a Rayleigh distribution of scale sigma has mean 1.25 sigma): a scale, summarized by its "
                "median and containment radii:", "", SEP_HEADER, sep_row("separation", d["sep"]), ""]

    lines = [
        f"# Position uncertainty vs {what} (#46)",
        "",
        f"{DESCRIPTIONS[args.source]}, matched by a result within {args.match_radius_arcsec:g}\", "
        f"band `{args.band if args.band is not None else 'all'}`. All values in arcsec. The clipped mean iteratively drops "
        f"points beyond {c:g} sigma of the running mean. SE mean = std / sqrt(N); SE median is the bootstrap "
        "standard deviation of the median (200 resamples); SE clipped mean = clipped std / sqrt(N kept). "
        "Signed offsets are result - ephemeris (dRA scaled by cos dec). "
        "Generated by `results/position_uncertainty.py`.",
        "",
        "![overview](overview.png)",
        "",
        *section(f"## 1. Per detection (N = {len(det):,} detections; {len({r.permid for r in det}):,} objects, "
                 f"{len({r.known_tracklet_id for r in det}):,} object-nights)", "detections",
                 f"dRA/dDec of each gathered detection within {args.detection_radius_arcsec:g}\" of the object's "
                 "predicted position (observed - predicted). The detection radius truncates the distribution, so "
                 "std is biased low and the separation percentiles are capped by it. Detections of one object-night "
                 "share its tracklet and are correlated, so the SEs here are optimistic -- measurements 2 and 3 "
                 "count independent units."),
        *section(f"## 2. Per object-night (N = {len(nightly):,} object-nights)", "object_night",
                 "Offset between the closest matching result's tracklet and the ephemeris tracklet, averaged over the "
                 "search's exposure times; each object on each night it was matched is one measurement (its closest "
                 "result, so redetections of one object on one night are not double counted). The separation is the "
                 "stored crossmatch mean separation."),
        *section(f"## 3. Per object (N = {len(data['object']['dra']):,} objects)", "object",
                 "Measurement 2 aggregated over each object's nights: the median over its nights, one number per "
                 f"object. Objects have {np.median(n_nights):.0f} night(s) at the median (max {max(n_nights)})."),
        *procedure_lines(args, out_dir),
    ]
    (out_dir / "summary.md").write_text("\n".join(lines))
    print(f"wrote {out_dir / 'summary.md'}")


if __name__ == "__main__":
    main()
