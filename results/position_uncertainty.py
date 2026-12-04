"""
Uncertainty in the centre of the positional-agreement distributions against numbered known objects (#46).

Three measurements, each summarized as mean / median / sigma-clipped mean with its standard deviation
and the standard error of the centre (``uncertainty.summarize``), written to a markdown file:

1. **Per detection**: the dRA/dDec residuals (observed - predicted) of every detection within the
   detection radius of a matched numbered object's predicted position (`astrometric_uncertainty.py`'s
   own data). N = detections.
2. **Per object-night**: the offset between the closest matching result's tracklet and the ephemeris
   tracklet, averaged over the search's exposure times, one measurement per object per night
   it was matched. N = object-nights. The *signed* dRA/dDec carry the centre (any systematic offset);
   the separation is a magnitude -- a scale, not a centre -- so it is summarized by its median and
   68%/95% containment radii (with bootstrap errors), not by a mean.
3. **Per object**: measurement 2 aggregated over each object's nights (the median over its nights, of
   dRA, dDec and separation), one measurement per numbered object. N = objects.

Usage (compute node; reads the full-survey database, read-only):

    DEEP_ASTEROIDS_DB=sqlite:////path/to/deep_asteroids_full_survey.sqlite \
        python results/position_uncertainty.py --band VR --out docs/results/position_uncertainty.md \
        --out-hist docs/results/position_uncertainty_offsets.png
"""
import argparse
import inspect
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
    p.add_argument("--out-hist", help="PNG: histograms of the per object-night and per-object offsets (measurements 2 and 3)")
    p.add_argument("--source", choices=SOURCES, default=DEFAULT_SOURCE,
                   help="Which known tracklets to compare against: 'mpchecker' (numbered real objects' ephemerides; "
                        "default), 'mpc_linked' (fits to their submitted observations) or 'synthetic' (the injected "
                        "objects' own ephemerides -- the truth; a cross-check)")
    p.add_argument("--match-radius-arcsec", type=float, default=DEFAULT_MATCH_RADIUS_ARCSEC)
    p.add_argument("--detection-radius-arcsec", type=float, default=DEFAULT_DETECTION_RADIUS_ARCSEC)
    p.add_argument("--clip-sigma", type=float, default=3.0, help="Sigma-clip threshold for the clipped mean")
    p.add_argument("--night", type=int, action="append", help="Only this night (repeatable)")
    p.add_argument("--run-id", action="append", help="Only this search run (repeatable)")
    p.add_argument("--band", default=None, help="Only searches of this band (e.g. VR), '' for legacy; default: all")
    return p.parse_args(argv)


DESCRIPTIONS = {
    "mpchecker": "Numbered real objects' mpchecker ephemerides",
    "mpc_linked": "Numbered real objects' fits to their submitted MPC observations (measured astrometry, not an ephemeris)",
    "synthetic": "Synthetic objects' ephemerides (the injected truth; single objects, i.e. `primary` components)",
}
PLOT_LABELS = {"mpchecker": "mpchecker ephemerides", "mpc_linked": "submitted-observation fits (mpc_linked)",
               "synthetic": "synthetic ephemerides"}
SEP_HEADER = ("| quantity | N | mean | median | 68.27% radius | 95% radius | SE median | SE 68.27% | SE 95% |\n"
              "|---|---:|---:|---:|---:|---:|---:|---:|---:|")


def sep_row(label, values):
    """A separation is non-negative, so its mean is not a centre; the median and containment radii are."""
    pc = percentiles(values)
    (med, se_med), (r68, se68), (r95, se95) = pc[50.0], pc[68.27], pc[95.0]
    return (f"| {label} | {len(values):,} | {np.mean(values):.5f} | {med:.5f} | {r68:.5f} | {r95:.5f} | "
            f"{se_med:.5f} | {se68:.5f} | {se95:.5f} |")


def link(fn):
    """A markdown link, relative to ``docs/results/``, to ``fn``'s source lines (the line range is read from the
    live code, so the links are right whenever this is regenerated)."""
    lines, start = inspect.getsourcelines(fn)
    path = Path(inspect.getsourcefile(fn)).resolve().relative_to(REPO)
    return f"[`{fn.__name__}`](../../{path}#L{start}-L{start + len(lines) - 1})"


def procedure_lines(args):
    """The step-by-step procedure behind the tables and plots above, linked to the code that does each step."""
    return [
        "## Procedure",
        "",
        "Run as `results/position_uncertainty.py --band VR --source <source>` against the full-survey database "
        f"(read-only); the entry point is {link(main)}. In order:",
        "",
        "1. **Crossmatch (done beforehand, not by this script).** "
        f"{link(match.crossmatch_results)} evaluates every result's linear tracklet and every known tracklet "
        "(`known_tracklet`: a linear fit per object per night) of the same night at the search's exposure times, and "
        "stores each pair within 30\" mean separation in the `crossmatch` table with its mean great-circle "
        f"separation. Exposure times are deep-db's UTC midpoints converted to TAI ({link(geometry.exposure_times_tai)}); "
        f"positions are `ra_0 + vra * t`, `dec_0 + vdec * t` ({link(geometry.positions)}).",
        f"2. **Select the pairs.** {link(uncertainty._matched)} takes the stored candidates with mean separation below "
        f"{args.match_radius_arcsec:g}\" whose known tracklet is of the requested source ({link(uncertainty._selection)}): "
        "`mpchecker` = numbered objects' ephemerides, `mpc_linked` = fits to their submitted MPC observations, "
        "`synthetic` = injected objects' `primary` ephemerides (binary-derived rows excluded). The band/run "
        "restriction is applied to the result ids in Python. "
        f"An object's identity is its `permid`, or `tno|asteroid:<orbit_id>` for a synthetic ({link(uncertainty._object_key)}).",
        f"3. **Measurement 1, per detection** ({link(uncertainty.position_residuals)}). For each pair, load the result's "
        f"gathered detections ({link(uncertainty._gathered_by_result)}) and evaluate the known tracklet's fit at each "
        f"detection's own time ({link(uncertainty._residuals)}): `dRA = wrap180(ra_obs - ra_pred) * cos(dec_pred)`, "
        f"`dDec = dec_obs - dec_pred`, in arcsec, observed - predicted. Keep detections within "
        f"{args.detection_radius_arcsec:g}\" of the prediction. N = detections kept.",
        f"4. **Measurement 2, per object-night** ({link(uncertainty.nightly_offsets)}). Of the several results that "
        "can match one known tracklet (redetections across CCDs and search cells), keep the closest, so each "
        "object on each night is one measurement. Recompute its signed offset "
        f"({link(uncertainty._tracklet_offsets)}): evaluate the result's tracklet and the known tracklet at the search's "
        "exposure times, difference them (result - ephemeris; dRA scaled by cos dec), and average over the exposure times. "
        "The separation is the stored crossmatch mean separation (a magnitude, always non-negative). N = object-nights.",
        f"5. **Measurement 3, per object** ({link(uncertainty.per_object)}). Group the object-nights by object identity and "
        "take the median over each object's nights of dRA, dDec and separation. N = objects.",
        f"6. **Summarize a signed quantity** ({link(uncertainty.summarize)}): mean, median, and a clipped mean (iteratively "
        f"drop points beyond {args.clip_sigma:g} sigma of the running mean, up to 10 rounds); sample standard deviation "
        "(ddof=1) of all points and of the kept ones; SE of the mean = std / sqrt(N); SE of the clipped mean = clipped std / "
        "sqrt(N kept); SE of the median = standard deviation of the median over 200 bootstrap resamples. "
        "Rows are formatted by "
        f"{link(row)}.",
        f"7. **Summarize a separation** ({link(uncertainty.percentiles)}). Its mean is not a centre (it is non-negative), so "
        "report the median and the 68.27% and 95% containment radii, each with a 200-resample bootstrap standard error "
        f"({link(sep_row)}).",
        f"8. **Plot** ({link(plots.plot_offset_hists)}): one histogram per quantity, per object-night on the top row and per "
        "object below. The x-range is the 0.5th-99.5th percentile (separations: 0 to the 99.5th), so the tail doesn't "
        "squash the peak; titles carry the statistics of all values. Signed panels mark the median and clipped mean; "
        "separation panels mark the median and 68%/95% radii.",
        "",
        "Caveats: the standard errors assume independent points. In measurement 1 the detections of one object-night "
        "share a tracklet, so its SEs are optimistic and the 1\" detection radius truncates the distribution (std "
        "biased low); measurements 2 and 3 count independent units. Per-object values mostly come from a single night.",
        "",
    ]


def main(argv=None):
    args = parse_args(argv)
    kw = dict(source=args.source, nights=args.night, run_ids=args.run_id, match_radius_arcsec=args.match_radius_arcsec,
              band=parse_band(args.band))
    with Session(get_db()) as session:
        det = position_residuals(session, detection_radius_arcsec=args.detection_radius_arcsec, **kw)
        nightly = nightly_offsets(session, **kw)
    if not det or not nightly:
        raise SystemExit("no detections of numbered known objects matched (is the crossmatch done?)")
    c = args.clip_sigma
    night = {"dra": [r.mean_dra_arcsec for r in nightly], "ddec": [r.mean_ddec_arcsec for r in nightly],
             "sep": [r.mean_sep_arcsec for r in nightly]}
    obj = {k: {p: np.median(v) for p, v in per_object(nightly, attr).items()}
           for k, attr in (("dra", "mean_dra_arcsec"), ("ddec", "mean_ddec_arcsec"), ("sep", "mean_sep_arcsec"))}
    obj = {k: list(v.values()) for k, v in obj.items()}
    n_nights = [len(v) for v in per_object(nightly, "night").values()]
    if args.out_hist:
        from deep_asteroids.viz.plots import plot_offset_hists

        plot_offset_hists(suptitle=f"offset between {PLOT_LABELS[args.source]} and matched tracklets (result - reference)", panels=[
            ("per object-night: dRA", night["dra"], True), ("per object-night: dDec", night["ddec"], True),
            ("per object-night: separation", night["sep"], False),
            ("per object (median over nights): dRA", obj["dra"], True),
            ("per object (median over nights): dDec", obj["ddec"], True),
            ("per object (median over nights): separation", obj["sep"], False),
        ], path=args.out_hist)
        print(f"wrote {args.out_hist}")
    lines = [
        "# Uncertainty in the centre of the positional agreement (#46)",
        "",
        f"{DESCRIPTIONS[args.source]} matched by a result within {args.match_radius_arcsec:g}\", "
        f"band `{args.band if args.band is not None else 'all'}`. All values in arcsec. The clipped mean iteratively drops "
        f"points beyond {c:g} sigma of the running mean. SE mean = std / sqrt(N); SE median is the bootstrap "
        "standard deviation of the median (200 resamples); SE clipped mean = clipped std / sqrt(N kept). "
        "Signed offsets are result - ephemeris (dRA scaled by cos dec). "
        "Generated by `results/position_uncertainty.py`.",
        "",
        f"## 1. Per detection (N = detections; {len({r.permid for r in det}):,} objects, {len({r.known_tracklet_id for r in det}):,} object-nights)",
        "",
        f"dRA/dDec of each gathered detection within {args.detection_radius_arcsec:g}\" of the object's predicted position "
        "(observed - predicted). The detection radius truncates the distribution, so std is "
        "biased low by the cut. Detections of one object-night share its tracklet and are correlated, so the SEs here "
        "are optimistic -- measurements 2 and 3 count independent units.",
        "",
        HEADER,
        row("dRA", [r.dra_arcsec for r in det], c, True),
        row("dDec", [r.ddec_arcsec for r in det], c, True),
        "",
        f"## 2. Per object-night (N = {len(nightly):,} object-nights)",
        "",
        "Offset between the closest matching result's tracklet and the ephemeris tracklet, averaged over the "
        "search's exposure times; each numbered object on each night it was matched is one measurement "
        "(its closest result, so redetections of one object on one night are not double counted).",
        "",
        "Signed offset -- the centre:",
        "",
        HEADER,
        row("dRA", night["dra"], c, True),
        row("dDec", night["ddec"], c, True),
        "",
        "Separation, hypot of the two (the stored crossmatch's mean great-circle separation). Non-negative, "
        "so its mean is biased high by the scatter even with zero offset (a Rayleigh distribution of scale "
        "sigma has mean 1.25 sigma): this is a scale, summarized by its median and containment radii:",
        "",
        SEP_HEADER,
        sep_row("separation", night["sep"]),
        "",
        f"## 3. Per object (N = {len(obj['dra']):,} objects)",
        "",
        "Measurement 2 aggregated over each object's nights: the median over its nights, one number per "
        f"object. Objects have {np.median(n_nights):.0f} night(s) at the median (max {max(n_nights)}).",
        "",
        HEADER,
        row("dRA", obj["dra"], c, True),
        row("dDec", obj["ddec"], c, True),
        "",
        SEP_HEADER,
        sep_row("separation", obj["sep"]),
        "",
    ]
    if args.out_hist and Path(args.out_hist).parent == Path(args.out).parent:
        lines += [f"![offset distributions]({Path(args.out_hist).name})", ""]
    lines += procedure_lines(args)
    with open(args.out, "w") as f:
        f.write("\n".join(lines))
    print("\n".join(lines))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
