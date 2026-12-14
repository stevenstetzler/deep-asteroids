"""Short-arc fit of one night's astrometry with a 2-body model seen from CTIO.

The object moves under the Sun's gravity, X(t) = X0 + V dt + a(X0) dt^2 / 2 (a 3-body jerk term is ~50 m over
a night and is ignored). The observer is CTIO's barycentric position, which includes both Earth's rotation
(diurnal parallax) and Earth's orbital motion. Predicted directions X(t) - O(t) are gnomonically projected
about the track's mean direction and compared with the measured positions.

Six parameters at the mean time t0: RA0, Dec0 (radians), distance D from CTIO (AU), the two angular rates
(rad/day along east and north), and the radial velocity dD/dt (AU/day). Light-time is not modelled: over a
night it is a constant delay, which only re-labels t0. Validated on Horizons' noise-free ephemeris of
2019 GP3 (D within 0.02%, residuals 0.004 mas); see README.md."""
import numpy as np
import astropy.units as u
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import least_squares

iers.conf.auto_download = False  # 2019-2021 are covered by astropy's bundled IERS-B table

GM_SUN = 0.01720209895 ** 2  # AU^3 / day^2
ARCSEC = 180 / np.pi * 3600
CTIO = EarthLocation.from_geodetic(lon=-70.80653 * u.deg, lat=-30.16967 * u.deg, height=2207 * u.m)  # Blanco


def unit(ra, dec):
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


def east_north(ra, dec):
    return (np.array([-np.sin(ra), np.cos(ra), 0.0]),
            np.array([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)]))


class ShortArc:
    """times: astropy Time; ra_deg/dec_deg: measured positions; sig_*: per-axis errors (arcsec, RA includes cos dec).

    observer="topocentric" (CTIO barycentric, the physical model), "geocentric" (Earth's centre: no diurnal
    parallax), or "rotation" (CTIO's geocentric offset only and no gravity: the earlier line + parallax model)."""

    def __init__(self, times, ra_deg, dec_deg, sig_ra=None, sig_dec=None, observer="topocentric"):
        times = Time(times)
        self.mjd = times.utc.mjd
        self.t0 = self.mjd.mean()
        self.dt = self.mjd - self.t0
        geo = CTIO.get_gcrs(times).cartesian.xyz.to_value(u.au).T
        earth = get_body_barycentric("earth", times).xyz.to_value(u.au).T
        self.O = {"topocentric": geo + earth, "geocentric": earth, "rotation": geo}[observer]
        self.gravity = observer != "rotation"
        self.sun = get_body_barycentric("sun", Time(self.t0, format="mjd", scale="utc")).xyz.to_value(u.au)
        uv = unit(np.radians(ra_deg), np.radians(dec_deg))
        c = uv.mean(0)
        self.c = c / np.linalg.norm(c)
        self.ra_c, self.dec_c = np.arctan2(self.c[1], self.c[0]), np.arcsin(self.c[2])
        self.e, self.n = east_north(self.ra_c, self.dec_c)
        self.obs = self.project(uv)
        n = len(self.mjd)
        self.sig = np.concatenate([np.ones(n) if sig_ra is None else np.asarray(sig_ra, float),
                                   np.ones(n) if sig_dec is None else np.asarray(sig_dec, float)])
        pc = np.polyfit(self.dt, self.O, 2)  # observer position and velocity at t0 (parametrization only)
        self.O0, self.VO = pc[2], pc[1]

    def project(self, v):
        """Gnomonic offsets (arcsec) about the track's mean direction: east block, then north block."""
        den = v @ self.c
        return np.concatenate([(v @ self.e) / den, (v @ self.n) / den]) * ARCSEC

    def model(self, p, dt=None, O=None):
        ra0, dec0, D, mua, mud, Ddot = p
        dt = self.dt if dt is None else dt
        O = self.O if O is None else O
        u0 = unit(ra0, dec0)
        e0, n0 = east_north(ra0, dec0)
        X0 = self.O0 + D * u0
        V = self.VO + Ddot * u0 + D * (mua * e0 + mud * n0)
        r = X0 - self.sun
        a = -GM_SUN * r / np.linalg.norm(r) ** 3 if self.gravity else 0 * r
        X = X0 + np.outer(dt, V) + 0.5 * np.outer(dt ** 2, a)
        return self.project(X - O)

    def resid(self, p):
        return (self.obs - self.model(p)) / self.sig

    def fit(self, starts=(0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.5, 4.0, 8.0)):
        """Least squares from several starting distances; keeps the best positive-distance solution.
        Sets self.p, self.cov (from the weighted Jacobian), self.chi2, self.dof."""
        n = len(self.mjd)
        xi, eta = self.obs[:n] / ARCSEC, self.obs[n:] / ARCSEC
        guess = [self.ra_c + xi.mean() / np.cos(self.dec_c), self.dec_c + eta.mean(),
                 None, np.polyfit(self.dt, xi, 1)[0], np.polyfit(self.dt, eta, 1)[0], 0.0]
        best = None
        for D in starts:
            guess[2] = D
            r = least_squares(self.resid, guess, x_scale=[1e-6, 1e-6, D, 1e-4, 1e-4, 1e-3], method="lm",
                              xtol=1e-14, ftol=1e-14)
            if r.x[2] > 0 and (best is None or r.cost < best.cost):
                best = r
        self.p = best.x
        self.cov = np.linalg.inv(best.jac.T @ best.jac)
        self.chi2 = 2 * best.cost
        self.dof = 2 * n - 6
        return self.p, self.cov
