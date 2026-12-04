# Timing uncertainty vs mpchecker ephemerides (#46)

Median dRA/dDec (observed - predicted, arcsec) of the detections within 1" of the mpchecker ephemerides' predicted position, as the time the prediction is evaluated at is shifted by -5 to +5 s in 0.1 s steps (matched within 2", band `VR`). Procedure: [`../README.md`](../README.md). Data: [`timing_uncertainty.csv`](timing_uncertainty.csv).

![timing scan](timing_uncertainty.png)

At zero offset: 1,006,896 detections, median dRA -0.01970", dDec -0.02666" (std 0.1249" / 0.1226").

Line fit to each median-vs-offset curve (see the procedure's step 7): if one timing error explained the offset, the two zero crossings would agree.

| axis | slope (arcsec/s) | fitted median at 0 s (arcsec) | shift that zeroes the median (s) |
|---|---:|---:|---:|
| dRA | +0.00708 | -0.01972 | +2.784 |
| dDec | +0.00089 | -0.02669 | +29.928 |
