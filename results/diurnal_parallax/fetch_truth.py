"""Write a truth ephemeris at the exposure times of a re-measured result (the CSV from #52's remeasure.py).

Output columns: mjd_utc, delta_au, ra_deg, dec_deg (one row per exposure in the input, in its order).

    python fetch_truth.py horizons "2019 GP3" deep-decam-A0c-ccd29-20190403-VR_11.csv truth.csv
        One request to JPL Horizons: astrometric (ICRF) RA/Dec and observer distance from W84 (DECam).
    python fetch_truth.py synthetic asteroid 4478565 primary deep-decam-A1a-ccd20-20210516-VR_13.csv truth.csv
        The injected positions from deep-db's synthetic_object_ephemeris, matched by detector exposure.
        delta_au is that table's `r` column, which does NOT describe the injected track (see README.md).

DEEP_DB overrides the deep-db SQLite path."""
import csv
import json
import os
import sqlite3
import sys
import urllib.parse
import urllib.request
from datetime import datetime

import numpy as np
from astropy.time import Time

DEEP_DB = os.environ.get("DEEP_DB", "/gscratch/dirac/stevengs/claude/.cache/deep_db/deep_database.sqlite")


def horizons(designation, rows, batch=50):
    """Sequential requests of `batch` times (Horizons caps the list length); rows matched by returned time."""
    t = Time(np.array([float(r["mjd_tai"]) for r in rows]), format="mjd", scale="tai").utc.mjd
    got = {}
    for i in range(0, len(t), batch):
        p = {"format": "json", "COMMAND": f"'DES={designation};'", "EPHEM_TYPE": "OBSERVER", "CENTER": "'W84@399'",
             "TLIST_TYPE": "MJD", "TIME_TYPE": "UT", "TLIST": " ".join(f"'{m:.8f}'" for m in t[i:i + batch]),
             "QUANTITIES": "'1,20'", "ANG_FORMAT": "DEG", "EXTRA_PREC": "YES", "CSV_FORMAT": "YES",
             "OBJ_DATA": "NO", "TIME_DIGITS": "FRACSEC"}
        req = urllib.request.Request("https://ssd.jpl.nasa.gov/api/horizons.api",
                                     data=urllib.parse.urlencode(p).encode())
        res = json.load(urllib.request.urlopen(req, timeout=120))["result"]
        for line in res.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines():
            c = [x.strip() for x in line.split(",")]
            m = Time(datetime.strptime(c[0], "%Y-%b-%d %H:%M:%S.%f"), scale="utc").mjd
            got[round(m * 86400)] = (float(c[5]), float(c[3]), float(c[4]))
    out = []
    for m in t:
        k = min(got, key=lambda x: abs(x - m * 86400))
        assert abs(k - m * 86400) < 1, f"no Horizons row for MJD {m}"
        out.append((float(m),) + got[k])
    return out


def synthetic(source, orbit_id, component, rows):
    db = sqlite3.connect(f"file:{DEEP_DB}?mode=ro&immutable=1", uri=True)
    q = """select e.midpoint_mjd, se.r, se.ra, se.dec from synthetic_object_ephemeris se
           join synthetic_object so on so.id = se.synthetic_object_id join exposure e on e.id = se.exposure_id
           where so.source = ? and so.orbit_id = ? and so.component = ? and se.detector_exposure_id = ?"""
    out = []
    for r in rows:
        hit = db.execute(q, (source, int(orbit_id), component, int(r["deep_db_detector_exposure_id"]))).fetchone()
        tai = Time(hit[0], format="mjd", scale="utc").tai.mjd
        assert abs(tai - float(r["mjd_tai"])) < 1e-8, (hit, r["mjd_tai"])
        out.append(tuple(float(x) for x in hit))
    return out


kind, args = sys.argv[1], sys.argv[2:]
src, dst = args[-2], args[-1]
rows = list(csv.DictReader(open(src)))
out = horizons(args[0], rows) if kind == "horizons" else synthetic(*args[:3], rows)
with open(dst, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["mjd_utc", "delta_au", "ra_deg", "dec_deg"])
    w.writerows([repr(x) for x in o] for o in out)
print(f"wrote {dst} ({len(out)} rows)")
