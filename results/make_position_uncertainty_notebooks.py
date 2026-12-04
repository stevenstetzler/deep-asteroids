"""
Writes one Jupyter notebook per source into ``docs/results/position_uncertainty/<mpchecker|mpc|synthetic>/``:
load the crossmatched detections, bin them by night and object, and reproduce that directory's plots and tables
(`results/position_uncertainty.py`'s output). The notebooks are written as plain nbformat-4 JSON (no nbformat
needed) with no outputs; run them with the deep-asteroids kernel on a compute node.

    python results/make_position_uncertainty_notebooks.py
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "docs" / "results" / "position_uncertainty"
DIRNAMES = {"mpchecker": "mpchecker", "mpc_linked": "mpc", "synthetic": "synthetic"}
WHAT = {
    "mpchecker": "the numbered real objects' **mpchecker ephemerides**",
    "mpc_linked": "the numbered real objects' **fits to their submitted MPC observations** (`mpc_linked`; measured "
                  "astrometry, not an ephemeris)",
    "synthetic": "the **synthetic objects'** ephemerides (the injected truth; `primary` components)",
}


def md(text):
    return {"cell_type": "markdown", "metadata": {}, "source": text.strip("\n").splitlines(keepends=True)}


def code(text):
    return {"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
            "source": text.strip("\n").splitlines(keepends=True)}


def cells(source):
    return [
        md(f"""
# Position uncertainty vs {source} (#46)

Reproduces the plots and tables in [`summary.md`](summary.md) from the database: it loads the crossmatched
detections of {WHAT[source]}, bins them by night and by object, and plots the dRA / dDec / separation
distributions of each level. (`results/position_uncertainty.py` is the script that wrote this directory; its
`summary.md` has the step-by-step procedure with links to the code.)

Three levels, each of dRA, dDec (signed, result/observed - ephemeris, arcsec) and their separation:

1. **detections** -- every gathered detection within the detection radius of the object's predicted position.
2. **object-nights** -- one value per object per night. The published plots use the *tracklet offset* (the result's
   tracklet minus the ephemeris tracklet, averaged over the exposure times; `nightly_offsets`). Section 4 also bins
   the detections by (night, object) directly, and compares the two.
3. **objects** -- the median over each object's nights.

**Run it on a compute node** (`salloc`, not a login node): loading the detections reads about a million rows from the
shared database (read-only) and takes several minutes on the full survey. Use `NIGHTS` to try it on a few nights first.
"""),
        code(f"""
# ---- parameters ----
SOURCE = "{source}"        # mpchecker | mpc_linked | synthetic
BAND = "VR"                # search band; None for every band
NIGHTS = None              # e.g. [20210909] to restrict to some nights
MATCH_RADIUS_ARCSEC = 2.0      # a result is matched to a known object below this mean separation
DETECTION_RADIUS_ARCSEC = 1.0  # a detection counts only within this separation of the prediction
CLIP_SIGMA = 3.0           # sigma-clipping threshold for the clipped mean
DB_URL = "sqlite:////gscratch/dirac/stevengs/claude/deep_asteroids_full_survey.sqlite"  # used if DEEP_ASTEROIDS_DB unset
OUT_DIR = None             # a directory to also write the figures to (default: temporary files)
CACHE = None               # a .pkl path: save the loaded tables there, and reuse it if it exists
"""),
        code("""
import dataclasses
import os
import tempfile

# stay inside the Slurm allocation: this is a shared cluster
_n = os.environ.get("SLURM_CPUS_PER_TASK", "1")
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_MAX_THREADS"):
    os.environ.setdefault(_v, _n)
os.environ.setdefault("DEEP_ASTEROIDS_DB", DB_URL)

import numpy as np
import pandas as pd
from IPython.display import Image, display
from sqlalchemy.orm import Session

from deep_asteroids.crossmatch.uncertainty import nightly_offsets, percentiles, position_residuals, summarize
from deep_asteroids.database import get_db
from deep_asteroids.database.search import parse_band
from deep_asteroids.viz import plots

pd.set_option("display.float_format", lambda x: f"{x:.5f}")
FIG_DIR = OUT_DIR or tempfile.mkdtemp(prefix="position_uncertainty_")
WHAT = {"mpchecker": "mpchecker ephemerides", "mpc_linked": "submitted-observation fits (mpc_linked)",
        "synthetic": "synthetic ephemerides"}[SOURCE]
print("database:", os.environ["DEEP_ASTEROIDS_DB"], "| figures:", FIG_DIR)
"""),
        md("""
## 1. Load the crossmatched detections

`position_residuals` takes every stored crossmatch candidate of `SOURCE` within `MATCH_RADIUS_ARCSEC`, loads the
matched result's gathered detections, evaluates the known tracklet's linear fit at each detection's own time, and keeps
the detections within `DETECTION_RADIUS_ARCSEC` of it. `nightly_offsets` gives the tracklet-vs-tracklet offset of the
closest matching result, per object-night. An object is identified by its `permid` (or `tno|asteroid:<orbit_id>` for a
synthetic object).
"""),
        code("""
if CACHE and os.path.exists(CACHE):
    det, nights_df = pd.read_pickle(CACHE)
else:
    kw = dict(source=SOURCE, nights=NIGHTS, match_radius_arcsec=MATCH_RADIUS_ARCSEC, band=parse_band(BAND))
    with Session(get_db()) as session:
        det_rows = position_residuals(session, detection_radius_arcsec=DETECTION_RADIUS_ARCSEC, **kw)
        night_rows = nightly_offsets(session, **kw)
    det = pd.DataFrame([dataclasses.asdict(r) for r in det_rows]).rename(
        columns={"permid": "object", "dra_arcsec": "dra", "ddec_arcsec": "ddec"})
    nights_df = pd.DataFrame([dataclasses.asdict(r) for r in night_rows]).rename(
        columns={"permid": "object", "mean_dra_arcsec": "dra", "mean_ddec_arcsec": "ddec", "mean_sep_arcsec": "sep"})
    if CACHE:
        pd.to_pickle((det, nights_df), CACHE)
det["sep"] = np.hypot(det.dra, det.ddec)
print(f"{len(det):,} detections of {det.object.nunique():,} objects on {det.night.nunique():,} nights "
      f"({det.groupby(['night', 'object']).ngroups:,} object-nights)")
print(f"{len(nights_df):,} tracklet offsets (object-nights) of {nights_df.object.nunique():,} objects")
det.head()
"""),
        md("""
## 2. Bin by night and object

* **detections -> object-night**: group the detections by (night, object) and take the median dRA and dDec
  (`n` = detections in the bin).
* **object-night -> object**: take the median over each object's nights.

The same is done for the tracklet offsets (`nights_df`), which is what the published object-night and object plots use.
The separation of a bin is the magnitude `hypot(dRA, dDec)` of its *binned* offset for the detection-binned version, and the
stored crossmatch mean separation for the tracklet version.
"""),
        code("""
# detections binned by (night, object), then by object
det_on = (det.groupby(["night", "object"]).agg(n=("dra", "size"), dra=("dra", "median"), ddec=("ddec", "median"))
          .reset_index())
det_on["sep"] = np.hypot(det_on.dra, det_on.ddec)
det_obj = (det_on.groupby("object").agg(n_nights=("night", "nunique"), dra=("dra", "median"), ddec=("ddec", "median"))
           .reset_index())
det_obj["sep"] = np.hypot(det_obj.dra, det_obj.ddec)

# tracklet offsets: already one per (object, night); then the median over each object's nights
trk_on = nights_df[["night", "object", "dra", "ddec", "sep"]]
trk_obj = (trk_on.groupby("object").agg(n_nights=("night", "nunique"), dra=("dra", "median"),
                                        ddec=("ddec", "median"), sep=("sep", "median")).reset_index())

print(f"detection-binned: {len(det_on):,} object-nights, {len(det_obj):,} objects")
print(f"tracklet offsets: {len(trk_on):,} object-nights, {len(trk_obj):,} objects "
      f"({trk_obj.n_nights.median():.0f} night(s) per object at the median, max {trk_obj.n_nights.max()})")
det_on.head()
"""),
        md("""
## 3. Reproduce the plots

`plots.plot_offset_hists` is the function `results/position_uncertainty.py` uses. The published object-night and object
levels are the tracklet offsets; the detection level is the detections themselves.
"""),
        code("""
LEVELS = [("detections", "per detection", det),
          ("object_night", "per object-night", trk_on),
          ("object", "per object", trk_obj)]


def show(panels, name, ncols, suptitle):
    path = plots.plot_offset_hists(panels, os.path.join(FIG_DIR, name), ncols=ncols, suptitle=suptitle)
    display(Image(filename=str(path)))


for stem, label, d in LEVELS:
    show([(f"{label}: dRA", d.dra, True), (f"{label}: dDec", d.ddec, True)], f"{stem}_offsets.png", 2,
         f"{label} vs {WHAT}")
    show([(f"{label}: separation", d.sep, False)], f"{stem}_separation.png", 1, f"{label} vs {WHAT}")
"""),
        code("""
show([(f"{label}: {q}", d[k], k != "sep") for _stem, label, d in LEVELS
      for q, k in (("dRA", "dra"), ("dDec", "ddec"), ("separation", "sep"))],
     "overview.png", 3, f"offsets vs {WHAT} (rows: detection, object-night, object)")
"""),
        md("""
## 4. Detection-binned vs tracklet offsets

Binning the detections by (night, object) is a different measurement from the tracklet offset: it averages the
detections' own scatter, while the tracklet offset compares two fitted lines. They should agree on the centre. Here they
are compared object-night by object-night.
"""),
        code("""
both = det_on.merge(trk_on, on=["night", "object"], suffixes=("_det", "_trk"))
for axis in ("dra", "ddec"):
    diff = both[f"{axis}_det"] - both[f"{axis}_trk"]
    print(f"{axis}: {len(both):,} object-nights in both; detection-binned - tracklet: median {diff.median():+.5f}\\", "
          f"MAD-sigma {1.4826 * (diff - diff.median()).abs().median():.5f}\\"")

import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
lim = float(np.percentile(np.abs(both[["dra_trk", "ddec_trk"]].to_numpy()), 99))
for ax, axis in zip(axes, ("dra", "ddec")):
    ax.plot(both[f"{axis}_trk"], both[f"{axis}_det"], ".", ms=2, alpha=0.3)
    ax.plot([-lim, lim], [-lim, lim], "k--", lw=1)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel(f"tracklet offset, {axis} (arcsec)")
    ax.set_ylabel(f"median of the night's detections, {axis} (arcsec)")
    ax.grid(alpha=0.25)
fig.suptitle("detections binned by (night, object) vs tracklet offsets")
fig.tight_layout()
"""),
        md("""
## 5. Summary tables

The centre of each signed distribution (mean / median / sigma-clipped mean, with their standard deviations and standard
errors; `summarize`) and the separation by its median and 68% / 95% containment radii (`percentiles`; a separation is
non-negative, so its mean is not a centre). These reproduce the tables in `summary.md`. The bootstrap errors resample
the full sample, so the detection level takes a minute or two.
"""),
        code("""
def centre_table(d):
    out = {}
    for name in ("dra", "ddec"):
        s = summarize(d[name].to_numpy(), clip_sigma=CLIP_SIGMA)
        out[name] = {"N": int(s["n"]), "mean": s["mean"], "median": s["median"], "clipped mean": s["clipped_mean"],
                     "std": s["std"], "clipped std": s["clipped_std"], "SE mean": s["se_mean"],
                     "SE median": s["se_median"], "SE clipped mean": s["se_clipped_mean"]}
    return pd.DataFrame(out).T


def separation_table(d):
    pc = percentiles(d["sep"].to_numpy())
    return pd.DataFrame({"N": [len(d)], "mean": [d["sep"].mean()], "median": [pc[50.0][0]],
                         "68.27% radius": [pc[68.27][0]], "95% radius": [pc[95.0][0]], "SE median": [pc[50.0][1]],
                         "SE 68.27%": [pc[68.27][1]], "SE 95%": [pc[95.0][1]]}, index=["separation"])


for _stem, label, d in LEVELS:
    print(f"== {label} (N = {len(d):,})")
    display(centre_table(d))
    display(separation_table(d))
"""),
        md("""
## Going further

The tables above are plain DataFrames, so any other cut is one line, e.g. by magnitude (`det.mag` is each detection's own
photometry) or by night:

```python
bright = det[det.mag < 20]
per_night = det.groupby("night")[["dra", "ddec"]].median()
```

Re-run sections 2-5 on the subset to see how the centre and spread change.
"""),
    ]


def notebook(source):
    return {
        "cells": cells(source),
        "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                     "language_info": {"name": "python"}},
        "nbformat": 4,
        "nbformat_minor": 4,
    }


def main():
    for source, dirname in DIRNAMES.items():
        path = ROOT / dirname / "position_uncertainty.ipynb"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(notebook(source), indent=1) + "\n")
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
