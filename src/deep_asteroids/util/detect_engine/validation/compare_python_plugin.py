"""Compare detect_and_measure's centroid_* columns against LSST's own Python
``base_SdssCentroid`` plugin (SingleFrameMeasurementTask), run on the same image
starting from the same peaks.

Usage (opt_lsst sourced, w_2023_38 set up, inside a Slurm job):
    detect_and_measure IMAGE --threshold-polarity positive --csv peaks.csv --metadata peaks.meta --quiet
    python compare_python_plugin.py IMAGE peaks.csv [--replace-with-noise]

By default the task's ``doReplaceWithNoise`` is turned off, since the engine does not
replace neighbouring footprints with noise; pass --replace-with-noise to see the
(random) differences that step makes for close pairs. Only positive-polarity rows
are compared.
"""
import argparse
import csv

import numpy as np
import lsst.afw.detection as afwDet
import lsst.afw.image as afwImage
import lsst.afw.table as afwTable
import lsst.meas.base as measBase
from lsst.afw.geom import SpanSet

parser = argparse.ArgumentParser()
parser.add_argument("image")
parser.add_argument("csv")
parser.add_argument("--replace-with-noise", action="store_true")
args = parser.parse_args()

exposure = afwImage.ExposureF(args.image)
rows = [r for r in csv.DictReader(open(args.csv)) if r["polarity"] == "positive"]

schema = afwTable.SourceTable.makeMinimalSchema()
config = measBase.SingleFrameMeasurementConfig()
config.plugins.names = ["base_SdssCentroid"]
for slot in ["centroid", "shape", "psfShape", "apFlux", "calibFlux", "gaussianFlux", "modelFlux", "psfFlux"]:
    setattr(config.slots, slot, None)
config.doReplaceWithNoise = args.replace_with_noise
task = measBase.SingleFrameMeasurementTask(schema=schema, config=config)

catalog = afwTable.SourceCatalog(schema)
for r in rows:
    record = catalog.addNew()
    # SdssCentroid only uses the footprint for its starting peak and its "centroid
    # inside the footprint" check, so a small disc around the peak stands in for it.
    footprint = afwDet.Footprint(SpanSet.fromShape(5, offset=(int(r["ix"]), int(r["iy"]))))
    footprint.addPeak(float(r["fx"]), float(r["fy"]), float(r["value"]))
    record.setFootprint(footprint)
task.run(catalog, exposure)

py_flag = np.asarray(catalog["base_SdssCentroid_flag"])
engine_flag = np.array([int(r["centroid_flag"]) for r in rows]).astype(bool)
both_ok = ~py_flag & ~engine_flag
d = np.hypot(catalog["base_SdssCentroid_x"] - np.array([float(r["centroid_x"]) for r in rows]),
             catalog["base_SdssCentroid_y"] - np.array([float(r["centroid_y"]) for r in rows]))
derr = np.hypot(catalog["base_SdssCentroid_xErr"] - np.array([float(r["centroid_x_err"]) for r in rows]),
                catalog["base_SdssCentroid_yErr"] - np.array([float(r["centroid_y_err"]) for r in rows]))
print(f"{len(rows)} peaks; flagged: python {py_flag.sum()}, engine {engine_flag.sum()}; "
      f"flags agree on {(py_flag == engine_flag).sum()}")
print(f"both unflagged: {both_ok.sum()}; max |position difference| {d[both_ok].max():.2e} px, "
      f"max |error difference| {derr[both_ok].max():.2e} px, peaks differing by >1e-4 px: {(d[both_ok] > 1e-4).sum()}")
