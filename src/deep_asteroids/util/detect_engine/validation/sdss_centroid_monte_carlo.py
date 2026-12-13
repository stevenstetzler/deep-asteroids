"""Monte Carlo of LSST's reference SdssCentroid (lsst.meas.base, w_2023_38) on
simulated Gaussian-PSF point sources: compares the empirical centroid scatter to the
reported xErr/yErr and to the Cramer-Rao bound sqrt(2)*sigma/SNR.

Usage (opt_lsst sourced, w_2023_38 set up, inside a Slurm job; ~3 min on 2 CPUs):
    python sdss_centroid_monte_carlo.py

Sources sit on a 40 px grid in an 800x800 image, so with sigma=3 (a 37 px PSF kernel)
sources along the image border get flag_near_edge -- that is the ~200 failures per
sigma=3 configuration (checked: at sigma=3, SNR=50 every failure is flag_near_edge),
an artifact of this layout, not of the algorithm."""
import sys, numpy as np
from math import erf, sqrt, pi
import lsst.afw.image as afwImage, lsst.afw.table as afwTable, lsst.afw.detection as afwDet
import lsst.geom as geom, lsst.meas.base as measBase
from lsst.afw.geom import SpanSet

rng = np.random.default_rng(12345)
B = 100.0            # sky variance per pixel (e-, gain 1)
SEP, NSIDE = 40, 20  # 400 sources per image
NIMG = 5             # -> 2000 trials per config

def pix_gauss_1d(n, mu, s):
    edges = np.arange(n + 1) - 0.5
    cdf = np.array([0.5 * (1 + erf((e - mu) / (sqrt(2) * s))) for e in edges])
    return np.diff(cdf)

def run(sig, snr, photon_noise):
    F = snr * sqrt(4 * pi * sig**2 * B)
    n = SEP * NSIDE
    schema = afwTable.SourceTable.makeMinimalSchema()
    cfg = measBase.SingleFrameMeasurementConfig()
    cfg.plugins.names = ["base_SdssCentroid"]
    cfg.slots.centroid = None; cfg.slots.shape = None; cfg.slots.psfShape = None
    cfg.slots.apFlux = None; cfg.slots.calibFlux = None; cfg.slots.gaussianFlux = None
    cfg.slots.modelFlux = None; cfg.slots.psfFlux = None
    task = measBase.SingleFrameMeasurementTask(schema=schema, config=cfg)
    dx_all, dy_all, ex_all, ey_all, nfail = [], [], [], [], 0
    k = int(np.ceil(6 * sig)) * 2 + 1
    for _ in range(NIMG):
        truth = rng.uniform(-0.5, 0.5, size=(NSIDE * NSIDE, 2))
        img = np.zeros((n, n)); 
        centers = []
        for idx in range(NSIDE * NSIDE):
            cx = SEP // 2 + SEP * (idx % NSIDE); cy = SEP // 2 + SEP * (idx // NSIDE)
            tx, ty = cx + truth[idx, 0], cy + truth[idx, 1]
            centers.append((cx, cy, tx, ty))
            px = pix_gauss_1d(SEP, tx - (cx - SEP // 2), sig)
            py = pix_gauss_1d(SEP, ty - (cy - SEP // 2), sig)
            img[cy - SEP // 2: cy + SEP // 2, cx - SEP // 2: cx + SEP // 2] += F * np.outer(py, px)
        var = B + (img if photon_noise else 0.0)
        noisy = img + rng.normal(size=img.shape) * np.sqrt(var)
        mi = afwImage.MaskedImageF(n, n)
        mi.image.array[:] = noisy; mi.variance.array[:] = var
        exp = afwImage.ExposureF(mi)
        exp.setPsf(afwDet.GaussianPsf(k, k, sig))
        cat = afwTable.SourceCatalog(schema)
        for (cx, cy, tx, ty) in centers:
            rec = cat.addNew()
            fp = afwDet.Footprint(SpanSet.fromShape(int(3 * sig) + 2, offset=(cx, cy)))
            # peak = brightest raw pixel near the source (what a detector would hand over)
            sub = noisy[cy - 1:cy + 2, cx - 1:cx + 2]
            jy, jx = np.unravel_index(np.argmax(sub), sub.shape)
            fp.addPeak(cx + jx - 1, cy + jy - 1, float(sub.max()))
            rec.setFootprint(fp)
        task.run(cat, exp)
        x = cat["base_SdssCentroid_x"]; y = cat["base_SdssCentroid_y"]
        xe = cat["base_SdssCentroid_xErr"]; ye = cat["base_SdssCentroid_yErr"]
        fl = cat["base_SdssCentroid_flag"]
        for i, (cx, cy, tx, ty) in enumerate(centers):
            if fl[i] or not np.isfinite(xe[i]): nfail += 1; continue
            dx_all.append(x[i] - tx); dy_all.append(y[i] - ty); ex_all.append(xe[i]); ey_all.append(ye[i])
    d = np.concatenate([dx_all, dy_all]); e = np.concatenate([ex_all, ey_all])
    rms = np.sqrt(np.mean(d**2))
    mad = 1.4826 * np.median(np.abs(d - np.median(d)))
    crlb = sqrt(2) * sig / snr
    pull = d / e
    return dict(sig=sig, snr=snr, ph=photon_noise, crlb=crlb, rms=rms, mad=mad, bias=np.mean(d),
                rep=np.median(e), pullsd=np.std(pull), pullmad=1.4826*np.median(np.abs(pull)), nok=len(dx_all), nfail=nfail)

print(f"{'phot':>4} {'sig':>4} {'snr':>4} {'CRLB':>7} {'emp_rms':>8} {'emp_mad':>8} {'rep_med':>8} "
      f"{'rep/emp':>7} {'emp/CRLB':>8} {'pull_sd':>7} {'pull_mad':>8} {'bias':>8} {'nfail':>5}")
for ph in [False, True]:
    for sig in [1.5, 2.0, 3.0]:
        for snr in [5, 10, 20, 50]:
            r = run(sig, snr, ph)
            print(f"{str(r['ph'])[0]:>4} {r['sig']:4.1f} {r['snr']:4d} {r['crlb']:7.4f} {r['rms']:8.4f} {r['mad']:8.4f} "
                  f"{r['rep']:8.4f} {r['rep']/r['mad']:7.2f} {r['mad']/r['crlb']:8.2f} {r['pullsd']:7.2f} {r['pullmad']:8.2f} "
                  f"{r['bias']:8.4f} {r['nfail']:5d}", flush=True)
