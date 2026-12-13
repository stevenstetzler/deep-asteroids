# Timing uncertainty vs synthetic ephemerides (#46)

Median dRA/dDec (observed - predicted, arcsec) of the detections within 1" of the synthetic ephemerides' predicted position, as the time the prediction is evaluated at is shifted by -5 to +5 s in 0.1 s steps (matched within 2", band `VR`). Procedure: [`../README.md`](../README.md). Data: [`timing_uncertainty.csv`](timing_uncertainty.csv).

![timing scan](timing_uncertainty.png)

At zero offset: 843,697 detections, median dRA +0.00149", dDec +0.00013" (std 0.1229" / 0.1243").

Line fit to each median-vs-offset curve (see the procedure's step 7): if one timing error explained the offset, the two zero crossings would agree.

| axis | slope (arcsec/s) | fitted median at 0 s (arcsec) | shift that zeroes the median (s) |
|---|---:|---:|---:|
| dRA | +0.00496 | +0.00144 | -0.291 |
| dDec | +0.00084 | +0.00013 | -0.151 |
