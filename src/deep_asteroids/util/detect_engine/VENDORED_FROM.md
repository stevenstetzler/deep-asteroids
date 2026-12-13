# Vendored from `salad/src/salad/detect/engine/`

`detect_and_measure.cc` and `detect_common.h` were vendored **byte-for-byte**
from `salad/src/salad/detect/engine/` as of 2026-11-12, and have since had
deep-asteroids' own additions (see "Local changes" below). They are
the real source-detection engine salad's searches used: a port of LSST's
`SourceDetectionTask.detectFootprints()` (PSF-matched-filter smoothing,
thresholding, peak finding, temporary local background, mask census) plus
forced PSF photometry at each peak, with no Python or LSST runtime
dependency once built. See that directory's `README.md` for what it does and
how it was validated against the LSST task's own output peak for peak.

The sibling `../cutout_engine/` vendors the forced-photometry/cutout
binary and a trimmed `detect_common.h`; the two directories deliberately do
not share a header (this one needs the whole detection algorithm, the other
would only pay for its includes). The two other pieces of salad's `engine/`
are not vendored: `detect_min.cc` (no ra/dec, so unusable for a search) and
`detect.sh`/`detect_csv_to_table.py` (a shell pipe converting the CSV to an
ecsv table; `../detect.py` parses the CSV and metadata directly).

`build.sh` is **adapted, not copied verbatim**: salad's loops over three
binaries sharing one flag set; this only builds `detect_and_measure`, with
the exact same include/link flags. (The linker prints a harmless warning that
`libfftw3f.so.3` is not found for `libmeas_extensions_psfex.so`; the binary
runs.)

## Local changes

- **`mask` column (#43):** the footprint's own mask-plane union, written after `mag`.
- **`centroid_*` columns (#46):** a sub-pixel centroid and its positional
  uncertainty per peak, from LSST's reference `SdssCentroidAlgorithm`
  (`meas_base`, linked directly; `build.sh` already linked it) with its
  default control, run on the exposure's own unsmoothed pixels and starting
  from the peak, as the `base_SdssCentroid` plugin does. Written after `mask`:
  `centroid_x`, `centroid_y`, `centroid_x_err`, `centroid_y_err` (pixels,
  1-sigma per axis; SdssCentroid gives no x-y covariance);
  `centroid_ra_deg`, `centroid_dec_deg` (Wcs at the centroid);
  `centroid_ra_cosdec_err_arcsec`, `centroid_dec_err_arcsec`,
  `centroid_ra_dec_cov_arcsec2` (the pixel errors propagated through the
  Wcs's local Jacobian into tangent-plane offsets, i.e. dRA·cos(dec) and
  dDec); and the algorithm's flags as 0/1 (`centroid_flag`, `_edge`,
  `_near_edge`, `_no_second_derivative`, `_almost_no_second_derivative`,
  `_not_at_maximum`, `_reset_to_peak`, `_bad_error`). Use only
  `centroid_flag == 0` rows: a failed centroid falls back to the peak.
  The existing `ra_deg`/`dec_deg` are unchanged (still at the integer peak:
  `fx`/`fy` equal `ix`/`iy` for every peak this detector finds).

  **The errors are inflated about 1.2x** for sky-limited sources, kept as the
  reference implementation computes them. SdssCentroid's error model adds a
  "source photon" term using the *total* variance at the peak pixel, which
  already includes the sky that its separate sky term counts. A Monte Carlo
  through the same algorithm (Gaussian PSF, sigma 1.5-3 px, SNR 5-50) gave
  pull widths, (measured - true)/error, of about 0.8. The centroid itself
  scatters at 1.03-1.14x the Cramer-Rao bound sqrt(2)·sigma_PSF/SNR. At
  SNR about 5 the pulls widen (0.65-0.8) and 5-7% of peaks fail (flagged).

  Verified on 2026-12-13 against `lsst.meas.base`'s own Python
  `SingleFrameMeasurementTask` (`base_SdssCentroid` only), using the same peaks
  on visit 845580 N11: identical flags on all 125 peaks, and positions equal to
  within 7e-7 px (the CSV's print precision), errors likewise, once the Python task's
  `doReplaceWithNoise` is off. That task replaces neighbouring footprints with
  random noise before measuring; this engine does not, so close pairs can differ
  from the task's default output. The first 17 columns and the metadata are
  byte-identical to the previous build's; one image takes about 2.3 s and 284 MB.
  The sky errors' 1 px central-difference Wcs Jacobian agrees with afw's own
  `SkyWcs.linearizePixelToSky` and with a 0.01 px difference to within 1e-6
  arcsec. Full methods and validation: `docs/positional_uncertainty.md`; scripts
  to reproduce the checks: `validation/`.

## Building

Requires the `opt_lsst` LSST Science Pipelines environment sourced (for
`g++` and the EUPS `*_DIR` variables `build.sh` reads), **once**, at build
time only. On Klone, inside a Slurm job (about 1.5 minutes):

```bash
cd src/deep_asteroids/util/detect_engine
source /mmfs1/gscratch/dirac/shared/opt_lsst/bin/opt_lsst.sh && opt_lsst setup w_2023_38
bash build.sh
```

The binary is git-ignored.

## Verified

Built against `w_2023_38` on 2026-11-12 and run on one real DECam
`differenceExp` (visit 845580, detector N11, night 20190402, field A0b),
its CSV and metadata output was **byte-identical** to salad's own
already-built `detect_and_measure` (125 peaks): same size binary (227,984
bytes), same peaks, same `MJD`. That run took 3.9 s and 284 MB.

The engine writes an `MJD` into each catalog's header; the search does not use
it. `search/catalog.py` labels every exposure with deep-db's exposure midpoint
instead, the time the known and synthetic ephemerides are evaluated at.
