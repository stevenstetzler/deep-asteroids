"""Independent check of ephemeris_survey.py's truth: JPL Horizons for a sample of mpchecker objects.

Selection (`select`): on each night, 5 mpchecker objects at the minimum, quartiles and maximum of the true
distance from ephemeris_survey_objects.csv -> horizons_selection.csv.

Fetch (`fetch`): for each selected object, one connection at a time (Horizons allows few concurrent requests):
  - astrometric RA/Dec and observer distance from W84 at every on-chip exposure (batches of 50 times);
  - heliocentric distance and osculating ecliptic elements at the fit's mean time t0.
Written to horizons/<night>_<object_id>.csv and horizons/elements.csv; resumable (skips what exists).

Compare (`compare`): deep-db mpchecker positions vs Horizons (offset and scatter), and the truth fit's
distance and elements vs Horizons -> horizons_check.txt (stdout).

Usage:  python horizons_check.py select|fetch|compare"""
import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime

import numpy as np
from astropy.time import Time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ephemeris_survey import DEEP_DB, NIGHTS, OBJ_CSV, night_exposures, positions, ro  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SEL_CSV, HDIR = os.path.join(HERE, "horizons_selection.csv"), os.path.join(HERE, "horizons")
API = "https://ssd.jpl.nasa.gov/api/horizons.api"
AU_KM = 1.495978707e8


def call(params):
    """One Horizons request (POST); retried with backoff; a pause after each so requests never overlap or burst."""
    for attempt in range(4):
        try:
            req = urllib.request.Request(API, data=urllib.parse.urlencode(params).encode())
            res = json.load(urllib.request.urlopen(req, timeout=120))
            time.sleep(1.0)
            if "result" not in res:
                raise RuntimeError(res.get("error", res))
            return res["result"]
        except Exception as e:  # noqa: BLE001
            print(f"  retry {attempt + 1}: {e}", flush=True)
            time.sleep(5 * 2 ** attempt)
    raise RuntimeError("Horizons request failed 4 times")


def observer(desig, mjd_utc, batch=50):
    got = {}
    for i in range(0, len(mjd_utc), batch):
        res = call({"format": "json", "COMMAND": f"'DES={desig};'", "EPHEM_TYPE": "OBSERVER", "CENTER": "'W84@399'",
                    "TLIST_TYPE": "MJD", "TIME_TYPE": "UT",
                    "TLIST": " ".join(f"'{m:.8f}'" for m in mjd_utc[i:i + batch]),
                    "QUANTITIES": "'1,19,20'", "ANG_FORMAT": "DEG", "EXTRA_PREC": "YES", "CSV_FORMAT": "YES",
                    "OBJ_DATA": "NO", "TIME_DIGITS": "FRACSEC"})
        for line in res.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines():
            c = [x.strip() for x in line.split(",")]
            m = Time(datetime.strptime(c[0], "%Y-%b-%d %H:%M:%S.%f"), scale="utc").mjd
            got[round(m * 86400)] = (float(c[3]), float(c[4]), float(c[5]), float(c[7]))  # ra, dec, r, delta
    out = []
    for m in mjd_utc:
        k = min(got, key=lambda x: abs(x - m * 86400))
        assert abs(k - m * 86400) < 1, f"no Horizons row for MJD {m}"
        out.append((m,) + got[k])
    return out


def osc_elements(desig, mjd_utc):
    jd_tdb = Time(mjd_utc, format="mjd", scale="utc").tdb.jd
    res = call({"format": "json", "COMMAND": f"'DES={desig};'", "EPHEM_TYPE": "ELEMENTS", "CENTER": "'500@10'",
                "REF_PLANE": "ECLIPTIC", "TLIST": f"'{jd_tdb:.8f}'", "OBJ_DATA": "NO", "CSV_FORMAT": "YES"})
    c = [x.strip() for x in res.split("$$SOE")[1].split("$$EOE")[0].strip().split(",")]
    # JDTDB, Calendar, EC, QR, IN, OM, W, Tp, N, MA, TA, A, AD, PR
    return dict(e=float(c[2]), i=float(c[4]), a=float(c[11]) / AU_KM)


if __name__ == "__main__":
    stage = sys.argv[1]
    if stage == "select":
        rows = [r for r in csv.DictReader(open(OBJ_CSV)) if r["source"] == "mpchecker"]
        sel = []
        for night, field in NIGHTS:
            rr = sorted((r for r in rows if r["night"] == night), key=lambda r: float(r["D"]))
            for q in (0, 0.25, 0.5, 0.75, 1.0):
                r = rr[round(q * (len(rr) - 1))]
                if r not in sel:
                    sel.append(r)
        with open(SEL_CSV, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(sel[0]))
            w.writeheader()
            w.writerows(sel)
        for r in sel:
            print(r["night"], r["name"], f"D {float(r['D']):.3f}  e {float(r['e']):.3f}  mag {r['mag']}")
    elif stage == "fetch":
        os.makedirs(HDIR, exist_ok=True)
        dd = ro(DEEP_DB)
        exps = {nf: night_exposures(dd, *nf) for nf in NIGHTS}
        el_path = os.path.join(HDIR, "elements.csv")
        done_el = {(r["night"], r["object_id"]) for r in csv.DictReader(open(el_path))} if os.path.exists(el_path) else set()
        for r in csv.DictReader(open(SEL_CSV)):
            path = os.path.join(HDIR, f"{r['night']}_{r['object_id']}.csv")
            if not os.path.exists(path):
                pos = positions(dd, dict(source="mpchecker", object_id=int(r["object_id"])), exps[(r["night"], r["field"])])
                obs = observer(r["name"], pos[:, 0])
                with open(path, "w", newline="") as f:
                    w = csv.writer(f)
                    w.writerow(["mjd_utc", "ra_deg", "dec_deg", "r_au", "delta_au", "deepdb_ra_deg", "deepdb_dec_deg"])
                    w.writerows([repr(float(x)) for x in o + (p[1], p[2])] for o, p in zip(obs, pos))
                print(f"{r['night']} {r['name']}: {len(obs)} positions", flush=True)
            if (r["night"], r["object_id"]) not in done_el:
                el = osc_elements(r["name"], float(r["t0"]))
                new = not os.path.exists(el_path)
                with open(el_path, "a", newline="") as f:
                    w = csv.DictWriter(f, fieldnames=["night", "object_id", "name", "t0", "a", "e", "i"])
                    if new:
                        w.writeheader()
                    w.writerow(dict(night=r["night"], object_id=r["object_id"], name=r["name"], t0=r["t0"], **el))
                print(f"{r['night']} {r['name']}: elements", flush=True)
        print("done")
    elif stage == "compare":
        el = {(r["night"], r["object_id"]): r for r in csv.DictReader(open(os.path.join(HDIR, "elements.csv")))}
        print(f"{'night':8s} {'object':12s} {'pos offset (mas)':>18s} {'rms':>5s} | {'D truth fit':>11s} {'Horizons':>9s} "
              f"{'diff':>7s} | {'a fit/Hor':>13s} {'e fit/Hor':>13s} {'i fit/Hor':>13s}")
        for r in csv.DictReader(open(SEL_CSV)):
            h = np.loadtxt(os.path.join(HDIR, f"{r['night']}_{r['object_id']}.csv"), delimiter=",", skiprows=1)
            cosd = np.cos(np.radians(h[:, 2]))
            dra, ddec = (h[:, 5] - h[:, 1]) * cosd * 3.6e6, (h[:, 6] - h[:, 2]) * 3.6e6
            off = np.hypot(dra.mean(), ddec.mean())
            rms = np.sqrt(np.mean((dra - dra.mean()) ** 2 + (ddec - ddec.mean()) ** 2))
            D_h = np.interp(float(r["t0"]), h[:, 0], h[:, 4])
            e = el[(r["night"], r["object_id"])]
            print(f"{r['night']:8s} {r['name']:12s} {off:18.1f} {rms:5.1f} | {float(r['D']):11.4f} {D_h:9.4f} "
                  f"{100 * (float(r['D']) / D_h - 1):+6.2f}% | {float(r['a']):6.3f}/{float(e['a']):6.3f} "
                  f"{float(r['e']):6.3f}/{float(e['e']):6.3f} {float(r['i']):6.2f}/{float(e['i']):6.2f}")
