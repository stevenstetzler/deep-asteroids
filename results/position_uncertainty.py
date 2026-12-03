"""
Uncertainty in the centre of the positional-agreement distributions against numbered known objects (#46).

Three measurements, each summarized as mean / median / sigma-clipped mean with its standard deviation
and the standard error of the centre (``uncertainty.summarize``), written to a markdown file:

1. **Per detection**: the dRA/dDec residuals (observed - predicted) of every detection within the
   detection radius of a matched numbered object's predicted position (`astrometric_uncertainty.py`'s
   own data). N = detections.
2. **Per object-night**: the separation between the ephemeris tracklet and the closest matching
   result's tracklet, averaged over the search's exposure times (the stored crossmatch
   ``mean_sep_arcsec``; the sum over exposures, ``total_sep_arcsec``, is reported alongside), one
   measurement per numbered object per night it was matched. N = object-nights.
3. **Per object**: measurement 2 aggregated over each object's nights (its median and its mean
   nightly separation), one measurement per numbered object. N = objects.

Usage (compute node; reads the full-survey database, read-only):

    DEEP_ASTEROIDS_DB=sqlite:////path/to/deep_asteroids_full_survey.sqlite \
        python results/position_uncertainty.py --band VR --out docs/results/position_uncertainty.md \
        --out-hist docs/results/position_uncertainty_separations.png
"""
import argparse
from pathlib import Path

import numpy as np
from sqlalchemy.orm import Session

from deep_asteroids.crossmatch.uncertainty import (
    DEFAULT_DETECTION_RADIUS_ARCSEC,
    DEFAULT_MATCH_RADIUS_ARCSEC,
    nightly_separations,
    per_object_separations,
    position_residuals,
    summarize,
)
from deep_asteroids.database import get_db
from deep_asteroids.database.search import parse_band

HEADER = ("| quantity | N | mean | median | clipped mean | std | clipped std | SE mean | SE median | SE clipped mean |\n"
          "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")


def row(label, values, clip_sigma, signed):
    s = summarize(values, clip_sigma=clip_sigma)
    f = (lambda x: f"{x:+.5f}") if signed else (lambda x: f"{x:.5f}")
    e = lambda x: f"{x:.5f}"
    return (f"| {label} | {s['n']:,} | {f(s['mean'])} | {f(s['median'])} | {f(s['clipped_mean'])} | {e(s['std'])} | "
            f"{e(s['clipped_std'])} | {e(s['se_mean'])} | {e(s['se_median'])} | {e(s['se_clipped_mean'])} |")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, help="Markdown file to write")
    p.add_argument("--out-hist", help="PNG: histograms of the separation distributions (measurements 2 and 3)")
    p.add_argument("--match-radius-arcsec", type=float, default=DEFAULT_MATCH_RADIUS_ARCSEC)
    p.add_argument("--detection-radius-arcsec", type=float, default=DEFAULT_DETECTION_RADIUS_ARCSEC)
    p.add_argument("--clip-sigma", type=float, default=3.0, help="Sigma-clip threshold for the clipped mean")
    p.add_argument("--night", type=int, action="append", help="Only this night (repeatable)")
    p.add_argument("--run-id", action="append", help="Only this search run (repeatable)")
    p.add_argument("--band", default=None, help="Only searches of this band (e.g. VR), '' for legacy; default: all")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    kw = dict(nights=args.night, run_ids=args.run_id, match_radius_arcsec=args.match_radius_arcsec,
              band=parse_band(args.band))
    with Session(get_db()) as session:
        det = position_residuals(session, detection_radius_arcsec=args.detection_radius_arcsec, **kw)
        nightly = nightly_separations(session, **kw)
    if not det or not nightly:
        raise SystemExit("no detections of numbered known objects matched (is the crossmatch done?)")
    by_object = per_object_separations(nightly)
    c = args.clip_sigma
    if args.out_hist:
        from deep_asteroids.viz.plots import plot_separation_hists

        plot_separation_hists([
            ("per object-night: mean separation", [r.mean_sep_arcsec for r in nightly]),
            ("per object-night: total separation (sum over exposures)", [r.total_sep_arcsec for r in nightly]),
            ("per object: median over nights", [np.median(v) for v in by_object.values()]),
        ], args.out_hist)
        print(f"wrote {args.out_hist}")
    lines = [
        "# Uncertainty in the centre of the positional agreement (#46)",
        "",
        f"Numbered known objects (`permid` set) matched by a result within {args.match_radius_arcsec:g}\", "
        f"band `{args.band if args.band is not None else 'all'}`. All values in arcsec. The clipped mean iteratively drops "
        f"points beyond {c:g} sigma of the running mean. SE mean = std / sqrt(N); SE median is the bootstrap "
        "standard deviation of the median (200 resamples); SE clipped mean = clipped std / sqrt(N kept). "
        "Generated by `results/position_uncertainty.py`.",
        "",
        f"## 1. Per detection (N = detections; {len({r.permid for r in det}):,} objects, {len({r.known_tracklet_id for r in det}):,} object-nights)",
        "",
        f"dRA/dDec of each gathered detection within {args.detection_radius_arcsec:g}\" of the object's predicted position "
        "(observed - predicted; dRA scaled by cos dec). The detection radius truncates the distribution, so std is "
        "biased low by the cut. Detections of one object-night share its tracklet and are correlated, so the SEs here "
        "are optimistic -- measurements 2 and 3 count independent units.",
        "",
        HEADER,
        row("dRA", [r.dra_arcsec for r in det], c, True),
        row("dDec", [r.ddec_arcsec for r in det], c, True),
        "",
        "## 2. Per object-night (N = object-nights)",
        "",
        "Separation between the ephemeris tracklet and the closest matching result's tracklet, averaged over the "
        "search's exposure times; each numbered object on each night it was matched is one measurement "
        "(its closest result, so redetections of one object on one night are not double counted). "
        "Always non-negative and bounded above by the match radius, so the SE of the centre is small but the "
        "distribution is not Gaussian.",
        "",
        HEADER,
        row("mean separation", [r.mean_sep_arcsec for r in nightly], c, False),
        row("total separation (sum over exposures)", [r.total_sep_arcsec for r in nightly], c, False),
        "",
        "## 3. Per object (N = objects)",
        "",
        "Measurement 2 aggregated over each object's nights: one number per numbered object. "
        f"Objects have {np.median([len(v) for v in by_object.values()]):.0f} night(s) at the median "
        f"(max {max(len(v) for v in by_object.values())}).",
        "",
        HEADER,
        row("median over nights", [np.median(v) for v in by_object.values()], c, False),
        row("mean over nights", [np.mean(v) for v in by_object.values()], c, False),
        "",
    ]
    if args.out_hist and Path(args.out_hist).parent == Path(args.out).parent:
        lines += [f"![separation distributions]({Path(args.out_hist).name})", ""]
    with open(args.out, "w") as f:
        f.write("\n".join(lines))
    print("\n".join(lines))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
