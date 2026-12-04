"""
Timing uncertainty against known objects' ephemerides (#46).

How sensitive the positional agreement of `astrometric_uncertainty.py` is to a timing error in the
known objects' ephemerides: for a grid of offsets applied to the known tracklet's evaluation time
(default [-5, +5]s, 0.1s steps -- 101 points), redoes the detection-level positional comparison (the
same matches, the same 1" detection radius) and logs the median and standard deviation of the kept
dRA/dDec at that offset. If a timing error explains a systematic offset, one shift zeroes both the dRA
and dDec medians; against the synthetic objects (the injected truth) it should be zero.

The crossmatch pairs and their gathered detections are fetched once and reused across every grid
point, so the whole scan costs about one `astrometric_uncertainty.py` run, not 101 of them.

Writes, into ``--out-dir`` (default ``docs/results/timing_uncertainty/<mpchecker|mpc|synthetic>``):
``timing_uncertainty.png`` (median dRA in C0, dDec in C1 against the offset, with a line at 0 arcsec),
``timing_uncertainty.csv`` (the scan) and ``summary.md``; and, in the directory above, ``README.md``,
the step-by-step procedure with links to the code.

Usage (compute node; reads the full-survey database, read-only):

    DEEP_ASTEROIDS_DB=sqlite:////path/to/deep_asteroids_full_survey.sqlite \
        python results/timing_uncertainty.py --band VR --source mpchecker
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
    time_offset_scan,
    write_time_offset_csv,
    zero_crossing,
)
from deep_asteroids.database import get_db
from deep_asteroids.database.search import parse_band
from deep_asteroids.viz import plots

REPO = Path(__file__).resolve().parents[1]
DEFAULT_OUT_ROOT = REPO / "docs" / "results" / "timing_uncertainty"
DIRNAMES = {"mpchecker": "mpchecker", "mpc_linked": "mpc", "synthetic": "synthetic"}
PLOT_LABELS = {"mpchecker": "mpchecker ephemerides", "mpc_linked": "submitted-observation fits (mpc_linked)",
               "synthetic": "synthetic ephemerides"}

DEFAULT_MIN_OFFSET_SECONDS = -5.0
DEFAULT_MAX_OFFSET_SECONDS = 5.0
DEFAULT_STEP_SECONDS = 0.1


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--source", choices=SOURCES, default=DEFAULT_SOURCE,
                   help="Known tracklets to compare against: mpchecker ephemerides (default), mpc_linked (submitted "
                        "observations) or synthetic (injected truth)")
    p.add_argument("--out-dir", type=Path,
                   help=f"Directory for the plot, CSV and summary (default {DEFAULT_OUT_ROOT}/<mpchecker|mpc|synthetic>)")
    p.add_argument("--min-offset-seconds", type=float, default=DEFAULT_MIN_OFFSET_SECONDS)
    p.add_argument("--max-offset-seconds", type=float, default=DEFAULT_MAX_OFFSET_SECONDS)
    p.add_argument("--step-seconds", type=float, default=DEFAULT_STEP_SECONDS)
    p.add_argument("--match-radius-arcsec", type=float, default=DEFAULT_MATCH_RADIUS_ARCSEC,
                   help="A result is matched to a known object below this mean separation")
    p.add_argument("--detection-radius-arcsec", type=float, default=DEFAULT_DETECTION_RADIUS_ARCSEC,
                   help="A gathered detection counts only within this separation of the predicted position")
    p.add_argument("--night", type=int, action="append", help="Only this night (repeatable)")
    p.add_argument("--run-id", action="append", help="Only this search run (repeatable)")
    p.add_argument("--band", default=None,
                   help="Only searches of this band (e.g. VR), or '' for the undefined-band (legacy) searches; "
                        "default: every band")
    return p.parse_args(argv)


def link(fn, base):
    """A markdown link, relative to the directory ``base``, to ``fn``'s source lines (the line range is read from
    the live code, so the links are right whenever this is regenerated)."""
    lines, start = inspect.getsourcelines(fn)
    path = Path(inspect.getsourcefile(fn)).resolve()
    return f"[`{fn.__name__}`]({os.path.relpath(path, base)}#L{start}-L{start + len(lines) - 1})"


def procedure_lines(args, base):
    """The step-by-step procedure behind the plots, linked (relative to ``base``) to the code that does each step."""
    L = lambda fn: link(fn, base)
    return [
        "# Timing uncertainty: procedure (#46)",
        "",
        "How the plots in the `<source>/` directories next to this file are made: the detection-level comparison of a "
        "result against a known object's tracklet, repeated with the tracklet evaluated at a shifted time. Run as "
        f"`results/timing_uncertainty.py --band VR --source <mpchecker|synthetic>` against the full-survey database "
        f"(read-only); the entry point is {L(main)}. In order:",
        "",
        "1. **Crossmatch (done beforehand, not by this script).** "
        f"{L(match.crossmatch_results)} evaluates every result's linear tracklet and every known tracklet "
        "(`known_tracklet`: a linear fit per object per night) of the same night at the search's exposure times and "
        f"stores each pair within 30\" mean separation in the `crossmatch` table. Exposure times are deep-db's UTC "
        f"midpoints converted to TAI ({L(geometry.exposure_times_tai)}).",
        f"2. **Select the pairs** ({L(uncertainty._matched)}, {L(uncertainty._selection)}): the stored candidates with "
        f"mean separation below {args.match_radius_arcsec:g}\" whose known tracklet is of the requested source -- "
        "`mpchecker` = numbered objects' ephemerides (the real objects), `synthetic` = the injected objects' `primary` "
        "ephemerides (the truth, a control: it cannot have a timing error against the images it was injected into).",
        f"3. **Fetch the detections once** ({L(uncertainty._gathered_by_result)}): each matched result's gathered "
        "detections, with the time of each. They are reused for every offset.",
        f"4. **Build the offset grid** ({L(uncertainty.time_offset_scan)}): "
        f"`np.arange({args.min_offset_seconds:g}, {args.max_offset_seconds:g} + step/2, {args.step_seconds:g})` -- "
        f"{int(round((args.max_offset_seconds - args.min_offset_seconds) / args.step_seconds)) + 1} offsets from "
        f"{args.min_offset_seconds:+g} s to {args.max_offset_seconds:+g} s ({args.step_seconds:g} s steps).",
        f"5. **For each offset, redo the comparison** ({L(uncertainty._residuals)}): evaluate the known tracklet's linear "
        "fit at `t_detection + offset` (the offset is added to the time the *prediction* is made at, so a positive "
        "offset moves the prediction along the object's motion), then `dRA = wrap180(ra_obs - ra_pred) * cos(dec_pred)` "
        f"and `dDec = dec_obs - dec_pred`, in arcsec, observed - predicted. Keep detections within "
        f"{args.detection_radius_arcsec:g}\" of the shifted prediction -- the cut is reapplied at each offset, so the "
        "sample changes slightly with offset.",
        "6. **Summarize each offset**: the number kept, and the median and standard deviation of dRA and dDec "
        f"(`TimeOffsetRow`; written by {L(write_time_offset_csv)} to `timing_uncertainty.csv`).",
        f"7. **Zero crossing** ({L(zero_crossing)}): a least-squares line through each axis's median-vs-offset curve gives "
        "its slope (arcsec/s, the object's mean motion on that axis), the fitted residual at zero offset, and the "
        "uniform time shift at which that axis's median would be zero. A residual that is a timing error gives the "
        "same shift in dRA and dDec.",
        f"8. **Plot** ({L(plots.plot_time_offset_scan)}): median dRA (C0) and dDec (C1) against the offset, with a dashed "
        "vertical line at 0 s and a line at 0 arcsec. The standard deviation is in the CSV, not plotted.",
        "",
        "Caveats: a single uniform shift is a crude model -- objects move at different rates and in different directions, "
        "so the pooled median is a population average; a timing error and, say, a constant astrometric-frame offset are "
        "only separable by their different dependence on the object's motion. The medians use detection-level points, "
        "which share tracklets within an object-night.",
        "",
    ]


def main(argv=None):
    args = parse_args(argv)
    out_dir = (args.out_dir or DEFAULT_OUT_ROOT / DIRNAMES[args.source]).resolve()
    # +epsilon so max_offset_seconds itself is included despite float step accumulation
    offsets = np.arange(args.min_offset_seconds, args.max_offset_seconds + args.step_seconds / 2, args.step_seconds)
    with Session(get_db()) as session:
        rows = time_offset_scan(
            session, offsets, nights=args.night, run_ids=args.run_id, match_radius_arcsec=args.match_radius_arcsec,
            detection_radius_arcsec=args.detection_radius_arcsec, band=parse_band(args.band), source=args.source)
    if not rows or not any(r.n for r in rows):
        raise SystemExit("no detections of known objects matched (is the crossmatch done?)")
    zero = min(rows, key=lambda r: abs(r.offset_seconds))
    print(f"{len(rows)} offset(s); {zero.n:,} detections kept at offset {zero.offset_seconds:+.2f}s")

    out_dir.mkdir(parents=True, exist_ok=True)
    write_time_offset_csv(rows, out_dir / "timing_uncertainty.csv")
    what = PLOT_LABELS[args.source]
    plots.plot_time_offset_scan(rows, out_dir / "timing_uncertainty.png",
                                title=f"positional residuals vs. a timing offset in the {what}")

    kept = [r for r in rows if r.n]
    off = [r.offset_seconds for r in kept]
    fits = {axis: zero_crossing(off, [getattr(r, f"median_{axis}_arcsec") for r in kept]) for axis in ("dra", "ddec")}
    summary = [
        f"# Timing uncertainty vs {what} (#46)",
        "",
        f"Median dRA/dDec (observed - predicted, arcsec) of the detections within {args.detection_radius_arcsec:g}\" of "
        f"the {what}' predicted position, as the time the prediction is evaluated at is shifted by "
        f"{args.min_offset_seconds:+g} to {args.max_offset_seconds:+g} s in {args.step_seconds:g} s steps "
        f"(matched within {args.match_radius_arcsec:g}\", band `{args.band if args.band is not None else 'all'}`). "
        "Procedure: [`../README.md`](../README.md). Data: [`timing_uncertainty.csv`](timing_uncertainty.csv).",
        "",
        "![timing scan](timing_uncertainty.png)",
        "",
        f"At zero offset: {zero.n:,} detections, median dRA {zero.median_dra_arcsec:+.5f}\", dDec "
        f"{zero.median_ddec_arcsec:+.5f}\" (std {zero.std_dra_arcsec:.4f}\" / {zero.std_ddec_arcsec:.4f}\").",
        "",
        "Line fit to each median-vs-offset curve (see the procedure's step 7): if one timing error explained the "
        "offset, the two zero crossings would agree.",
        "",
        "| axis | slope (arcsec/s) | fitted median at 0 s (arcsec) | shift that zeroes the median (s) |",
        "|---|---:|---:|---:|",
        *[f"| {name} | {fits[k][0]:+.5f} | {fits[k][1]:+.5f} | {fits[k][2]:+.3f} |"
          for k, name in (("dra", "dRA"), ("ddec", "dDec"))],
        "",
    ]
    (out_dir / "summary.md").write_text("\n".join(summary))
    (out_dir.parent / "README.md").write_text("\n".join(procedure_lines(args, out_dir.parent)))
    print(f"wrote {out_dir} and {out_dir.parent / 'README.md'}")


if __name__ == "__main__":
    main()
