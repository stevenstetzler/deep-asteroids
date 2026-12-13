"""Check the engine's sky-error columns: its Wcs Jacobian is a 1 px central difference of
tangent-plane offsets (CentroidMeasurer in detect_and_measure.cc). Compares the propagated
errors against afw's own SkyWcs.linearizePixelToSky (1 px forward differences of the same
tangent-plane offsets) and against a fine (0.01 px) central difference.

Usage (opt_lsst sourced, w_2023_38 set up):
    python wcs_jacobian_check.py IMAGE peaks.csv
"""
import csv, sys, numpy as np
import lsst.afw.image as afwImage, lsst.geom as geom
img, csv_path = sys.argv[1], sys.argv[2]
wcs = afwImage.ExposureF(img).getWcs()
rows = [r for r in csv.DictReader(open(csv_path)) if r["centroid_flag"] == "0"]

def J_central(x, y, h):
    c = wcs.pixelToSky(geom.Point2D(x, y))
    def off(dx, dy):
        o = c.getTangentPlaneOffset(wcs.pixelToSky(geom.Point2D(x + dx, y + dy)))
        return np.array([o[0].asArcseconds(), o[1].asArcseconds()])
    return np.column_stack([(off(h, 0) - off(-h, 0)) / (2 * h), (off(0, h) - off(0, -h)) / (2 * h)])

def J_afw(x, y):
    return wcs.linearizePixelToSky(geom.Point2D(x, y), geom.arcseconds).getLinear().getMatrix()

def errs(J, sx, sy):
    S = J @ np.diag([sx**2, sy**2]) @ J.T
    return np.array([np.sqrt(S[0, 0]), np.sqrt(S[1, 1]), S[0, 1]])

eng, afw, fine, jdiff_afw, jdiff_eng = [], [], [], [], []
for r in rows:
    x, y, sx, sy = (float(r[k]) for k in ("centroid_x", "centroid_y", "centroid_x_err", "centroid_y_err"))
    Jf, Ja, Je = J_central(x, y, 0.01), J_afw(x, y), J_central(x, y, 1.0)
    eng.append([float(r["centroid_ra_cosdec_err_arcsec"]), float(r["centroid_dec_err_arcsec"]),
                float(r["centroid_ra_dec_cov_arcsec2"])])
    afw.append(errs(Ja, sx, sy)); fine.append(errs(Jf, sx, sy))
    jdiff_afw.append(np.abs(Ja - Jf).max() / np.abs(Jf).max()); jdiff_eng.append(np.abs(Je - Jf).max() / np.abs(Jf).max())
eng, afw, fine = map(np.array, (eng, afw, fine))
J0 = J_central(float(rows[0]["centroid_x"]), float(rows[0]["centroid_y"]), 0.01)
print(f"{len(rows)} good centroids. Example Jacobian (arcsec/px), rows=(xi, eta), cols=(x, y):\n{np.round(J0, 5)}")
print(f"max relative Jacobian difference vs fine: engine 1px-central {max(jdiff_eng):.2e}, afw 1px-forward {max(jdiff_afw):.2e}")
for i, name in enumerate(["ra_cosdec_err", "dec_err"]):
    print(f"{name}: max |engine-fine| = {np.abs(eng[:, i] - fine[:, i]).max():.2e} arcsec, "
          f"max |afw-fine| = {np.abs(afw[:, i] - fine[:, i]).max():.2e} arcsec, max |engine-afw| rel = "
          f"{np.max(np.abs(eng[:, i] - afw[:, i]) / afw[:, i]):.2e}")
print(f"ra_dec_cov: max |engine-fine| = {np.abs(eng[:, 2] - fine[:, 2]).max():.2e} arcsec^2, "
      f"max |afw-fine| = {np.abs(afw[:, 2] - fine[:, 2]).max():.2e}; median |cov| = {np.median(np.abs(fine[:, 2])):.2e}, "
      f"median sigma_ra*sigma_dec = {np.median(fine[:, 0] * fine[:, 1]):.2e}")
