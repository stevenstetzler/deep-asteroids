"""Angle from opposition of every DEEP night/field/band sequence in deep-db's exposure records.

phi is the field centre's ecliptic longitude minus the anti-Sun longitude at the sequence's mean mid-exposure time
(geocentric, apparent equinox of date); beta is the ecliptic latitude. Ivezic et al. (2001) calibrated the
circular-orbit distance on |phi| < 15 deg. Writes field_opposition.csv here and prints the long VR sequences
(>= 40 exposures: the nights that were searched).

DEEP_DB overrides the deep-db SQLite path."""
import os
import sqlite3
import numpy as np
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_sun, GeocentricTrueEcliptic
import astropy.units as u
from astropy.utils import iers
iers.conf.auto_download = False
DEEP_DB = os.environ.get("DEEP_DB", "/gscratch/dirac/stevengs/claude/.cache/deep_db/deep_database.sqlite")
HERE = os.path.dirname(os.path.abspath(__file__))
c = sqlite3.connect(f"file:{DEEP_DB}?mode=ro", uri=True)
rows = c.execute("""select n.night, f.name, e.band, count(*), avg(e.midpoint_mjd), min(e.midpoint_mjd), max(e.midpoint_mjd),
  avg(e.ra), avg(e.dec), min(e.ra), max(e.ra) from exposure e join night n on e.night_id=n.id join field f on e.field_id=f.id
  where e.midpoint_mjd is not null group by n.night, f.name, e.band order by n.night, f.name""").fetchall()
out = []
for night, field, band, n, mjd, t0, t1, ra, dec, ramin, ramax in rows:
    t = Time(mjd, format="mjd", scale="utc")
    ecl = SkyCoord(ra * u.deg, dec * u.deg, frame="icrs").transform_to(GeocentricTrueEcliptic(equinox=t))
    sun = get_sun(t).transform_to(GeocentricTrueEcliptic(equinox=t))
    phi = (ecl.lon.deg - (sun.lon.deg + 180) + 180) % 360 - 180
    # solar elongation from phi and beta (the Sun lies on the ecliptic): cos(180 - elong) = cos(beta) cos(phi)
    elong = 180 - np.degrees(np.arccos(np.cos(np.radians(ecl.lat.deg)) * np.cos(np.radians(phi))))
    out.append((night, field, band, n, (t1 - t0) * 24, ra, dec, phi, ecl.lat.deg, elong, ramax - ramin))
import csv
w = csv.writer(open(os.path.join(HERE, "field_opposition.csv"), "w", newline=""))
w.writerow(["night", "field", "band", "n_exp", "span_h", "ra_deg", "dec_deg", "phi_deg", "beta_deg", "elong_deg", "ra_range"])
for r in out:
    w.writerow([r[0], r[1], r[2], r[3], f"{r[4]:.2f}", f"{r[5]:.3f}", f"{r[6]:.3f}", f"{r[7]:+.2f}", f"{r[8]:+.2f}", f"{r[9]:.2f}", f"{r[10]:.3f}"])
long = [r for r in out if r[2] == "VR" and r[3] >= 40]
near = [r for r in long if abs(r[7]) < 15]
print(f"{len(long)} long VR sequences (>= 40 exposures); {len(near)} with |phi| < 15 deg "
      f"({sum(r[4] >= 3.5 for r in near)} of them >= 3.5 h, {sum(abs(r[7]) < 5 for r in near)} within 5 deg)")
for r in long:
    print(f"{r[0]} {r[1]:5s} n={r[3]:4d} span {r[4]:5.2f} h  dec {r[6]:+6.1f}  phi {r[7]:+7.2f}  beta {r[8]:+6.2f}  "
          f"elong {r[9]:6.2f}" + ("  |phi| < 15" if abs(r[7]) < 15 else ""))
