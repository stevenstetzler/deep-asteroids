"""Re-measure every image of one result with the detection engine's SdssCentroid columns (#46/#54), for #51.

For each exposure the result's tracklet touches, runs detect_and_measure on the differenceExp and keeps the
detection whose peak is nearest the tracklet's predicted position (within 1.5"). Writes
<run_id>_<result_num>.csv next to this script (the engine's own CSVs are cached in work/).

Usage (inside a Slurm job, with the engine built by build.sh; about 10 min for 103 images on 2 CPUs):
    DEEP_ASTEROIDS_DB=<url> python remeasure.py deep-decam-A0b-ccd41-20190402-VR 24

DEEP_ASTEROIDS_DB defaults to the read-only full-survey SQLite snapshot (see docs/database.md)."""
import csv, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from sqlalchemy import create_engine, select
from sqlalchemy.orm import Session
from deep_asteroids.database.images import Image
from deep_asteroids.ingest.fit import sep_arcsec, utc_to_tai
from deep_asteroids.viz.result import predict, resolve_result, touched_exposures

DB = os.environ.get("DEEP_ASTEROIDS_DB") or (
    "sqlite:///file:/mmfs1/gscratch/dirac/stevengs/claude/deep_asteroids_full_survey_ro.sqlite?mode=ro&immutable=1&uri=true")
BIN = str(Path(__file__).resolve().parents[2] / "src/deep_asteroids/util/detect_engine/detect_and_measure")
run_id, result_num = sys.argv[1], int(sys.argv[2])
out = Path(__file__).resolve().parent; work = out / "work"; work.mkdir(parents=True, exist_ok=True)

with Session(create_engine(DB)) as s:
    sd, tracklet, gathered = resolve_result(s, run_id, result_num)
    exposures = touched_exposures(sd, tracklet)
    ids = [e.deep_db_detector_exposure_id for e in exposures]
    images = {i.deep_db_detector_exposure_id: i.uri for i in
              s.scalars(select(Image).where(Image.deep_db_detector_exposure_id.in_(ids), Image.product_type == "differenceExp"))}
    jobs = []
    for e in exposures:
        if e.deep_db_detector_exposure_id in images:
            t = float(utc_to_tai(e.midpoint_mjd)); ra, dec = predict(tracklet, t)
            jobs.append((e.deep_db_detector_exposure_id, t, float(ra), float(dec), images[e.deep_db_detector_exposure_id]))
    print(f"{len(exposures)} touched exposures, {len(jobs)} with images")

def run(job):
    deid, t, ra, dec, uri = job
    path = work / f"{deid}.csv"
    if not path.exists():
        subprocess.run([BIN, uri, "--csv", str(path), "--metadata", str(work / f"{deid}.meta"), "--quiet"],
                       check=True, capture_output=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
    rows = list(csv.DictReader(open(path)))
    best = None
    for r in rows:
        d = sep_arcsec(float(r["ra_deg"]), float(r["dec_deg"]), ra, dec)
        if d <= 1.5 and (best is None or d < best[0]):
            best = (d, r)
    return job, best

with ThreadPoolExecutor(max_workers=int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))) as pool:
    done = list(pool.map(run, jobs))

keys = ["snr", "mag", "fx", "fy", "centroid_x", "centroid_y", "centroid_x_err", "centroid_y_err", "centroid_ra_deg",
        "centroid_dec_deg", "centroid_ra_cosdec_err_arcsec", "centroid_dec_err_arcsec", "centroid_ra_dec_cov_arcsec2",
        "centroid_flag", "centroid_flag_not_at_maximum", "centroid_flag_near_edge", "ra_deg", "dec_deg"]
with open(out / f"{run_id}_{result_num}.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["deep_db_detector_exposure_id", "mjd_tai", "pred_ra", "pred_dec", "found", "peak_sep_arcsec"] + keys)
    for (deid, t, ra, dec, uri), best in done:
        w.writerow([deid, repr(t), repr(ra), repr(dec), int(best is not None), "" if best is None else f"{best[0]:.4f}"]
                   + ([best[1][k] for k in keys] if best else [""] * len(keys)))
print("wrote", out / f"{run_id}_{result_num}.csv")
