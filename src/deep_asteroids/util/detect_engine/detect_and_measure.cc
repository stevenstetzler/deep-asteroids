// detect_and_measure.cc -- detect_min.cc plus two extra conversions, using
// the exposure's own persisted models rather than any external one, exactly
// as detection_on_image.py's detect() does:
//   - RA/Dec: exposure.getWcs()->pixelToSky(Point2D(fx,fy)) (equivalent to
//     detection_on_image.py's `exposure.wcs.getTransform().applyForward(...)`).
//   - mag: a port of detection_on_image.py's logL_position() -- a
//     single-parameter, weighted-least-squares PSF flux fit at the peak's
//     *integer* (ix,iy) position (Whidden et al. 2019 Eq. 19/20/22:
//     psi/phi/alpha_ML), then that flux's magnitude via the exposure's own
//     PhotoCalib. This is NOT simply instFluxToMagnitude(value) on the raw
//     peak pixel value -- detect()'s own production output has no such
//     column; its `forced_mag` (what this file's `mag` reproduces) is
//     exactly this PSF-fit quantity, computed by forced_exposures() calling
//     logL_position(exposure, Point2D(i_x, i_y), shift=[0, 0]) for every
//     peak. Only the shift=[0,0] case is ported, since that's the only one
//     detect()'s own call to it ever uses (scipy.ndimage.shift with a zero
//     shift is a no-op) -- see computeForcedPhotometry() below.
//
// The detection algorithm itself is identical to detect_min's -- both
// binaries call detect_common::runDetection() so they run the exact same
// compiled logic. See detect_min.cc's own top comment and ../README.md for
// what that algorithm is and what's been validated. This file adds the
// CLI/output layer plus the forced-photometry step above.
//
// A negative-polarity peak's fitted flux can come out negative too, so its
// `mag` can come out NaN (log of a negative number) -- same as what
// PhotoCalib::instFluxToMagnitude does in Python on a negative flux, not a
// special case here.
//
// deep-asteroids addition (issue #46, not in salad's copy): a sub-pixel
// centroid and its positional uncertainty per peak, from LSST's own
// reference `SdssCentroidAlgorithm` (meas_base, linked directly, default
// SdssCentroidControl, run on the exposure's own unsmoothed pixels starting
// from the peak -- exactly what the `base_SdssCentroid` plugin does when no
// earlier centroid slot exists). See measureCentroid() below for the
// centroid_* columns this adds and the known ~1.2x inflation of its errors.
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <string>
#include <vector>

#include "detect_common.h"

#include "lsst/afw/geom/SkyWcs.h"
#include "lsst/afw/image/PhotoCalib.h"
#include "lsst/afw/table/Source.h"
#include "lsst/geom/Point.h"
#include "lsst/geom/SpherePoint.h"
#include "lsst/meas/base/CentroidUtilities.h"
#include "lsst/meas/base/SdssCentroid.h"
#include "lsst/meas/base/exceptions.h"

namespace dc = detect_common;

namespace {

struct ForcedPhotometry {
    double flux;            // alpha_ML = c/a, i.e. psi/phi (Whidden et al. 2019 Eq. 22)
    double fluxSigma;       // 1/sqrt(a), the flux estimate's standard deviation
    double snr;             // c/sqrt(a) (Eq. 26) -- not flux/fluxSigma, matching logL_position's own comment on this
    double logLikelihood;   // -0.5 * sum(weights * (flux*model - stamp)^2)
    double mag;             // photoCalib->instFluxToMagnitude(flux)
};

/// Port of detection_on_image.py's logL_position(), restricted to the
/// shift=(0,0) case -- the only one detect()'s own forced_exposures() call
/// ever uses. A single-parameter (flux) weighted-least-squares fit of the
/// exposure's own Psf model (evaluated at `position`, normalized to unit
/// flux) against the exposure's own pixels, inverse-variance-weighted, over
/// the Psf's own image bbox at that position (clipped to the exposure's
/// bbox, same as `psfBBox.clip(eBBox)` there). `position` should be the
/// peak's *integer* (ix, iy) -- detect()'s own call passes
/// Point2D(i_x, i_y), not the float centroid, so callers here should match
/// that for parity (validated directly against forced_mag -- see
/// ../README.md).
ForcedPhotometry computeForcedPhotometry(dc::Exposure const& exposure, lsst::geom::Point2D const& position) {
    auto psf = exposure.getPsf();
    auto photoCalib = exposure.getPhotoCalib();

    lsst::geom::Box2I psfBBox = psf->computeImageBBox(position);
    psfBBox.clip(exposure.getBBox());

    auto psfImage = psf->computeImage(position);  // shared_ptr<Image<double>>, sums to unity, unclipped bbox
    dc::image::Image<double> model(*psfImage, psfBBox, dc::image::PARENT, true);

    dc::image::Image<dc::Pixel> stampF(*exposure.getMaskedImage().getImage(), psfBBox, dc::image::PARENT, false);
    dc::image::Image<double> stamp(stampF, true);

    dc::image::Image<lsst::afw::image::VariancePixel> varianceF(*exposure.getMaskedImage().getVariance(), psfBBox,
                                                                   dc::image::PARENT, false);
    dc::image::Image<double> variance(varianceF, true);

    auto modelArr = model.getArray();
    auto stampArr = stamp.getArray();
    auto varianceArr = variance.getArray();
    auto shape = modelArr.getShape();

    // c = Psi (signal), a = Phi (noise) -- Whidden et al. 2019 Eq. 19/20.
    double c = 0.0, a = 0.0;
    for (int y = 0; y < shape[0]; ++y) {
        for (int x = 0; x < shape[1]; ++x) {
            double w = 1.0 / varianceArr[y][x];
            double m = modelArr[y][x];
            double s = stampArr[y][x];
            c += m * s * w;
            a += m * m * w;
        }
    }
    double flux = c / a;
    double fluxSigma = 1.0 / std::sqrt(a);
    double snr = c / std::sqrt(a);

    double logL = 0.0;
    for (int y = 0; y < shape[0]; ++y) {
        for (int x = 0; x < shape[1]; ++x) {
            double w = 1.0 / varianceArr[y][x];
            double residual = flux * modelArr[y][x] - stampArr[y][x];
            logL += w * residual * residual;
        }
    }
    logL *= -0.5;

    double mag = photoCalib->instFluxToMagnitude(flux);

    return ForcedPhotometry{flux, fluxSigma, snr, logL, mag};
}

/// One peak's SdssCentroid measurement, plus its position and uncertainty
/// on the sky.
struct CentroidMeasurement {
    double x, y;          // pixels (PARENT coordinates, same frame as fx/fy)
    double xErr, yErr;    // pixels, 1-sigma, per axis (SdssCentroid gives no x-y covariance)
    double raDeg, decDeg;  // exposure Wcs at (x, y)
    // 1-sigma sky uncertainties propagated from (xErr, yErr) through the
    // Wcs's local Jacobian, in tangent-plane (xi, eta) coordinates: xi is
    // the *great-circle* offset along increasing RA, i.e. dRA * cos(dec),
    // eta is dDec. The cross term is nonzero whenever the pixel grid is
    // rotated relative to RA/Dec, even though x and y errors are independent.
    double raCosDecErrArcsec, decErrArcsec, raDecCovArcsec2;
    bool flag, flagEdge, flagNearEdge, flagNoSecondDerivative, flagAlmostNoSecondDerivative,
            flagNotAtMaximum, flagResetToPeak, flagBadError;
};

/// Runs LSST's reference SdssCentroidAlgorithm (meas_base) on one peak at a
/// time, the same way the `base_SdssCentroid` measurement plugin does with
/// its default config (binmax=16, peakMin=-1, wfac=1.5,
/// doFootprintCheck=true, maxDistToPeak=-1): starting position = the peak
/// (the record's footprint's first peak, since there is no earlier
/// centroid slot), rounded to the nearest pixel; PSF-smoothed 3x3
/// quadratic+quartic interpolation from there; failures reset x/y to the
/// peak and set flags (MeasurementError -> fail(record, error), any other
/// exception -> fail(record, nullptr), as SingleFrameMeasurementTask does).
///
/// KNOWN BIAS, deliberately not patched (reference implementation kept
/// as-is): xErr/yErr overestimate the true centroid scatter by about 1.2x
/// for sky-limited sources. SdssCentroid's error model adds a "source
/// photon" term using the *total* variance at the peak pixel, which already
/// includes the sky that its separate sky term counts -- the sky variance
/// is double-counted. Monte Carlo through this exact algorithm (Gaussian
/// PSF, sigma 1.5-3 px, SNR 5-50) gave pull widths (measured-true)/err of
/// ~0.8; the centroid itself scatters at ~1.03-1.14x the Cramer-Rao bound
/// sqrt(2)*sigma_psf/SNR. At SNR ~5 pulls widen (~0.65-0.8) and ~5-7% of
/// peaks fail (flagged).
class CentroidMeasurer {
public:
    CentroidMeasurer()
            : _schema(lsst::afw::table::SourceTable::makeMinimalSchema()),
              // SdssCentroidAlgorithm::measure() looks this field up by name to
              // centroid negative-polarity peaks (minima) correctly.
              _negativeKey(_schema.addField<lsst::afw::table::Flag>("flags_negative",
                                                                      "peak is from negative-polarity detection")),
              _algorithm(_control, NAME, _schema),
              _centroidKey(_schema[NAME]),
              _flag(flagKey("flag")),
              _flagEdge(flagKey("flag_edge")),
              _flagNearEdge(flagKey("flag_near_edge")),
              _flagNoSecondDerivative(flagKey("flag_noSecondDerivative")),
              _flagAlmostNoSecondDerivative(flagKey("flag_almostNoSecondDerivative")),
              _flagNotAtMaximum(flagKey("flag_notAtMaximum")),
              _flagResetToPeak(flagKey("flag_resetToPeak")),
              _flagBadError(flagKey("flag_badError")),
              _catalog(_schema) {}

    CentroidMeasurement measure(dc::Exposure const& exposure, dc::detection::Footprint const& footprint,
                                dc::detection::PeakRecord const& peak, bool negative,
                                lsst::afw::geom::SkyWcs const& wcs) {
        // A footprint can hold several peaks, and SdssCentroid always starts
        // from (and its footprint check resets to) the footprint's *first*
        // peak -- so give each peak its own footprint: same pixels, only
        // that peak.
        auto single = std::make_shared<dc::detection::Footprint>(footprint.getSpans(), footprint.getRegion());
        single->addPeak(peak.getFx(), peak.getFy(), peak.getPeakValue());

        // Every record stays alive in _catalog, as in the LSST measurement
        // task. Don't use a throwaway table->makeRecord() per peak instead:
        // afw hands a freed record's memory to the next record *without*
        // clearing its flag bits, so a failure flag (measure() only ever
        // sets flags, never clears them) leaks into every later peak --
        // found by comparing against the Python plugin (117 vs 3 flagged).
        auto record = _catalog.addNew();
        record->setFootprint(single);
        record->set(_negativeKey, negative);
        try {
            _algorithm.measure(*record, exposure);
        } catch (lsst::meas::base::MeasurementError& e) {
            _algorithm.fail(*record, &e);
        } catch (lsst::pex::exceptions::Exception&) {
            _algorithm.fail(*record, nullptr);
        }

        lsst::meas::base::CentroidResult c = record->get(_centroidKey);
        CentroidMeasurement m;
        m.x = c.x;
        m.y = c.y;
        m.xErr = c.xErr;
        m.yErr = c.yErr;
        m.flag = record->get(_flag);
        m.flagEdge = record->get(_flagEdge);
        m.flagNearEdge = record->get(_flagNearEdge);
        m.flagNoSecondDerivative = record->get(_flagNoSecondDerivative);
        m.flagAlmostNoSecondDerivative = record->get(_flagAlmostNoSecondDerivative);
        m.flagNotAtMaximum = record->get(_flagNotAtMaximum);
        m.flagResetToPeak = record->get(_flagResetToPeak);
        m.flagBadError = record->get(_flagBadError);

        double const nan = std::nan("");
        m.raDeg = m.decDeg = m.raCosDecErrArcsec = m.decErrArcsec = m.raDecCovArcsec2 = nan;
        if (!std::isfinite(m.x) || !std::isfinite(m.y)) return m;
        lsst::geom::SpherePoint center = wcs.pixelToSky(lsst::geom::Point2D(m.x, m.y));
        m.raDeg = center.getRa().asDegrees();
        m.decDeg = center.getDec().asDegrees();

        // Local Jacobian d(xi, eta)/d(x, y) by central differences of 1 px
        // (the Wcs is smooth on that scale), then Sigma_sky = J diag(xErr^2,
        // yErr^2) J^T.
        auto offset = [&](double dx, double dy) {
            auto o = center.getTangentPlaneOffset(wcs.pixelToSky(lsst::geom::Point2D(m.x + dx, m.y + dy)));
            return std::make_pair(o.first.asArcseconds(), o.second.asArcseconds());
        };
        auto px = offset(1.0, 0.0), mx = offset(-1.0, 0.0), py = offset(0.0, 1.0), my = offset(0.0, -1.0);
        double const dXiDx = 0.5 * (px.first - mx.first), dEtaDx = 0.5 * (px.second - mx.second);
        double const dXiDy = 0.5 * (py.first - my.first), dEtaDy = 0.5 * (py.second - my.second);
        double const vx = m.xErr * m.xErr, vy = m.yErr * m.yErr;
        m.raCosDecErrArcsec = std::sqrt(dXiDx * dXiDx * vx + dXiDy * dXiDy * vy);
        m.decErrArcsec = std::sqrt(dEtaDx * dEtaDx * vx + dEtaDy * dEtaDy * vy);
        m.raDecCovArcsec2 = dXiDx * dEtaDx * vx + dXiDy * dEtaDy * vy;
        return m;
    }

private:
    static constexpr char const* NAME = "base_SdssCentroid";

    lsst::afw::table::Key<lsst::afw::table::Flag> flagKey(std::string const& suffix) const {
        return _schema.find<lsst::afw::table::Flag>(std::string(NAME) + "_" + suffix).key;
    }

    lsst::afw::table::Schema _schema;
    lsst::afw::table::Key<lsst::afw::table::Flag> _negativeKey;
    lsst::meas::base::SdssCentroidControl _control;
    lsst::meas::base::SdssCentroidAlgorithm _algorithm;
    lsst::meas::base::CentroidResultKey _centroidKey;
    lsst::afw::table::Key<lsst::afw::table::Flag> _flag, _flagEdge, _flagNearEdge, _flagNoSecondDerivative,
            _flagAlmostNoSecondDerivative, _flagNotAtMaximum, _flagResetToPeak, _flagBadError;
    lsst::afw::table::SourceCatalog _catalog;
};

void usage(char const* prog) {
    std::cerr
        << "usage: " << prog << " <exposure.fits> [options]\n"
        << "  --sigma S                  detection threshold, pixel_stdev units (default: 5.0)\n"
        << "  --npix-min N               minimum footprint size in pixels (default: 1)\n"
        << "  --threshold-polarity P     positive, negative, or both (default: positive)\n"
        << "  --psf-sigma S              override the measured PSF sigma used for smoothing/growing\n"
        << "                             (forced photometry still needs the exposure's real Psf model)\n"
        << "  --no-smooth                skip PSF-matched-filter convolution (default: on)\n"
        << "  --no-temp-local-background skip temporary local background subtraction (default: on)\n"
        << "  --exclude-mask-planes P,P  comma-separated mask planes to zero before thresholding\n"
        << "                             (default: EDGE,SAT,SUSPECT,BAD,NO_DATA,STREAK,CROSSTALK,NOT_DEBLENDED)\n"
        << "  --csv path                 write every final peak as CSV ('-' for stdout)\n"
        << "                             columns: detect_min's plus ra_deg,dec_deg,flux,flux_sigma,\n"
        << "                             snr,log_likelihood,mag (the last five from forced PSF\n"
        << "                             photometry at the peak, i.e. detect()'s own forced_* / mag columns),\n"
        << "                             then LSST SdssCentroid's centroid_x,centroid_y,centroid_x_err,\n"
        << "                             centroid_y_err (px), centroid_ra_deg,centroid_dec_deg,\n"
        << "                             centroid_ra_cosdec_err_arcsec,centroid_dec_err_arcsec,\n"
        << "                             centroid_ra_dec_cov_arcsec2 and centroid_flag* (0/1) columns\n"
        << "  --heavy path               write every final footprint's own pixel values as CSV\n"
        << "  --metadata path            write exposure-level KEY=VALUE metadata ('-' for stdout) --\n"
        << "                             MJD,VISIT,DETECTOR,THRESHOLD,MASKED_*,IMAGE_PATH, matching\n"
        << "                             detection_on_image.py's own peaks.meta; feed to\n"
        << "                             ../detect_csv_to_table.py's --meta-file\n"
        << "  --quiet                    suppress the human-readable summary/preview on stdout\n";
}

dc::Options parseArgs(int argc, char** argv) {
    if (argc < 2) {
        usage(argv[0]);
        std::exit(2);
    }
    dc::Options opts;
    opts.path = argv[1];
    for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) {
                usage(argv[0]);
                std::exit(2);
            }
            return argv[++i];
        };
        if (arg == "--sigma") opts.thresholdSigma = std::stod(next());
        else if (arg == "--npix-min") opts.npixMin = std::stoi(next());
        else if (arg == "--threshold-polarity") {
            opts.thresholdPolarity = next();
            if (opts.thresholdPolarity != "positive" && opts.thresholdPolarity != "negative"
                && opts.thresholdPolarity != "both") {
                std::cerr << "error: --threshold-polarity must be positive, negative, or both\n";
                std::exit(2);
            }
        }
        else if (arg == "--psf-sigma") opts.psfSigmaOverride = std::stod(next());
        else if (arg == "--no-smooth") opts.doSmooth = false;
        else if (arg == "--no-temp-local-background") opts.doTempLocalBackground = false;
        else if (arg == "--exclude-mask-planes") opts.excludeMaskPlanes = dc::splitCsv(next());
        else if (arg == "--csv") opts.csvPath = next();
        else if (arg == "--heavy") opts.heavyPath = next();
        else if (arg == "--metadata") opts.metadataPath = next();
        else if (arg == "--dump-background") opts.backgroundPath = next();
        else if (arg == "--dump-middle") opts.middlePath = next();
        else if (arg == "--dump-middle-raw") opts.middleRawPath = next();
        else if (arg == "--quiet") opts.quiet = true;
        else {
            usage(argv[0]);
            std::exit(2);
        }
    }
    if (opts.csvPath == "-" && opts.metadataPath == "-") {
        std::cerr << "error: --csv - and --metadata - can't both go to stdout -- give --metadata a real path "
                      "(e.g. --metadata meta.txt), since detect_csv_to_table.py --meta-file reads it separately "
                      "from the piped CSV\n";
        std::exit(2);
    }
    return opts;
}

}  // namespace

int main(int argc, char** argv) {
    dc::Options opts = parseArgs(argc, argv);

    // See detect_min.cc's own copy of this comment / StdoutSuppressor's doc
    // comment in detect_common.h: piping the peak CSV (or metadata) to
    // stdout (--csv -, --metadata -) needs LSST's own stdout-bound logging
    // suppressed for the read+detect+measure window, or it corrupts the
    // stream.
    std::unique_ptr<dc::StdoutSuppressor> suppressor;
    if (opts.csvPath == "-" || opts.metadataPath == "-") suppressor = std::make_unique<dc::StdoutSuppressor>();

    auto exposure = dc::Exposure::readFits(opts.path);
    if (!opts.quiet) {
        auto const& mi = exposure.getMaskedImage();
        std::cout << "read " << opts.path << " -- " << mi.getWidth() << "x" << mi.getHeight() << " pixels\n";
    }

    // Computed from the exposure as read, before runDetection() below
    // mutates its mask -- see detect_min.cc's own copy of this comment.
    dc::Metadata metadata = dc::computeMetadata(exposure, opts);

    auto wcs = exposure.getWcs();
    auto photoCalib = exposure.getPhotoCalib();
    auto psf = exposure.getPsf();
    if (!wcs) {
        suppressor.reset();
        std::cerr << "error: exposure has no Wcs; can't convert fx/fy to ra/dec\n";
        return 1;
    }
    if (!photoCalib) {
        suppressor.reset();
        std::cerr << "error: exposure has no PhotoCalib; can't convert flux to mag\n";
        return 1;
    }
    if (!psf) {
        suppressor.reset();
        std::cerr << "error: exposure has no Psf; can't run forced photometry (needed even with --psf-sigma,\n"
                      "       which only overrides the *detection* smoothing/growing sigma)\n";
        return 1;
    }

    dc::DetectionOutput out = [&] {
        try {
            return dc::runDetection(exposure, opts);
        } catch (lsst::pex::exceptions::Exception const& e) {
            suppressor.reset();
            std::cerr << "error: " << e.what() << "\n";
            std::exit(1);
        }
    }();
    suppressor.reset();  // restore real stdout before any of our own output below

    if (!opts.quiet) std::cout << "psf sigma: " << out.sigma << " px\n";

    std::size_t totalFootprints = 0, totalPeaks = 0;
    for (auto const& [fpSet, label, sign] : out.polarityResults) {
        totalFootprints += fpSet->getFootprints()->size();
        for (auto const& fp : *fpSet->getFootprints()) totalPeaks += fp->getPeaks().size();
    }

    if (!opts.quiet) {
        std::cout << "found " << totalFootprints << " footprint(s) at " << opts.thresholdSigma
                  << "-sigma, npixMin=" << opts.npixMin << ", polarity=" << opts.thresholdPolarity
                  << " (doSmooth=" << opts.doSmooth << " doTempLocalBackground=" << opts.doTempLocalBackground
                  << ")\n"
                  << totalPeaks << " peak(s) total\n";
    }

    // --- peak CSV: detect_min's columns plus ra_deg/dec_deg (from the
    // exposure's own Wcs, evaluated at the peak's float centroid fx/fy),
    // flux/flux_sigma/snr/log_likelihood/mag (from forced PSF photometry at
    // the peak's integer ix/iy position, via the exposure's own Psf +
    // PhotoCalib -- see computeForcedPhotometry() above; this is what
    // detect()'s own forced_flux/forced_sigma/snr/log_likelihood/forced_mag
    // columns are, not a simpler raw-peak-value magnitude), and mask (the
    // footprint's own mask-plane union, dc::footprintMaskUnion() -- not just
    // the peak pixel's, which can miss a defect the footprint clearly sits
    // on; this is deep-asteroids' own addition, there is no equivalent
    // detect() column). ---
    if (!opts.csvPath.empty()) {
        std::ofstream csvFile;
        if (opts.csvPath != "-") csvFile.open(opts.csvPath);
        std::ostream& csvOut = (opts.csvPath == "-") ? std::cout : csvFile;
        csvOut << "polarity,footprint_id,footprint_area,ix,iy,fx,fy,value,significance,ra_deg,dec_deg,"
                  "flux,flux_sigma,snr,log_likelihood,mag,mask,"
                  "centroid_x,centroid_y,centroid_x_err,centroid_y_err,centroid_ra_deg,centroid_dec_deg,"
                  "centroid_ra_cosdec_err_arcsec,centroid_dec_err_arcsec,centroid_ra_dec_cov_arcsec2,"
                  "centroid_flag,centroid_flag_edge,centroid_flag_near_edge,centroid_flag_no_second_derivative,"
                  "centroid_flag_almost_no_second_derivative,centroid_flag_not_at_maximum,"
                  "centroid_flag_reset_to_peak,centroid_flag_bad_error\n";
        CentroidMeasurer centroider;
        csvOut << std::fixed << std::setprecision(6);
        auto middleVariance = out.middle.getVariance()->getArray();
        auto middleOrigin = out.middle.getXY0();
        int footprintId = 0;
        for (auto const& [fpSet, label, sign] : out.polarityResults) {
            for (auto const& fp : *fpSet->getFootprints()) {
                auto maskUnion = dc::footprintMaskUnion(*fp, out.maskedImage);
                for (auto const& peak : fp->getPeaks()) {
                    int mx = peak.getIx() - middleOrigin.getX();
                    int my = peak.getIy() - middleOrigin.getY();
                    double significance = std::nan("");
                    if (my >= 0 && my < middleVariance.getShape()[0] && mx >= 0 && mx < middleVariance.getShape()[1]) {
                        significance = sign * peak.getPeakValue() / std::sqrt(middleVariance[my][mx]);
                    }
                    lsst::geom::SpherePoint sky = wcs->pixelToSky(lsst::geom::Point2D(peak.getFx(), peak.getFy()));
                    // detect()'s own forced_exposures() call passes the
                    // peak's *integer* (i_x, i_y), not (fx, fy) -- matched
                    // here for parity.
                    ForcedPhotometry phot = computeForcedPhotometry(
                        exposure, lsst::geom::Point2D(peak.getIx(), peak.getIy()));
                    csvOut << label << "," << footprintId << "," << fp->getArea() << "," << peak.getIx() << ","
                           << peak.getIy() << "," << peak.getFx() << "," << peak.getFy() << "," << peak.getPeakValue()
                           << "," << significance << "," << sky.getRa().asDegrees() << "," << sky.getDec().asDegrees()
                           << "," << phot.flux << "," << phot.fluxSigma << "," << phot.snr << "," << phot.logLikelihood
                           << "," << phot.mag << "," << static_cast<unsigned int>(maskUnion);
                    // ra_deg/dec_deg above stay at the peak (fx, fy), unchanged
                    // from salad; the centroid_* columns are the sub-pixel
                    // SdssCentroid position and its uncertainty.
                    CentroidMeasurement cen = centroider.measure(exposure, *fp, peak, sign < 0, *wcs);
                    csvOut << "," << cen.x << "," << cen.y << "," << cen.xErr << "," << cen.yErr << ","
                           << cen.raDeg << "," << cen.decDeg << "," << cen.raCosDecErrArcsec << ","
                           << cen.decErrArcsec << "," << cen.raDecCovArcsec2 << "," << int(cen.flag) << ","
                           << int(cen.flagEdge) << "," << int(cen.flagNearEdge) << ","
                           << int(cen.flagNoSecondDerivative) << "," << int(cen.flagAlmostNoSecondDerivative) << ","
                           << int(cen.flagNotAtMaximum) << "," << int(cen.flagResetToPeak) << ","
                           << int(cen.flagBadError) << "\n";
                }
                ++footprintId;
            }
        }
        if (!opts.quiet && opts.csvPath != "-") std::cout << "wrote " << totalPeaks << " peak(s) to " << opts.csvPath << "\n";
    }

    // --- exposure-level metadata: MJD/VISIT/DETECTOR/THRESHOLD/MASKED_*/
    // IMAGE_PATH, matching detection_on_image.py's own peaks.meta -- see
    // computeMetadata()/writeMetadata() in detect_common.h. ---
    if (!opts.metadataPath.empty()) {
        std::ofstream metaFile;
        if (opts.metadataPath != "-") metaFile.open(opts.metadataPath);
        std::ostream& metaOut = (opts.metadataPath == "-") ? std::cout : metaFile;
        dc::writeMetadata(metaOut, metadata);
        if (!opts.quiet && opts.metadataPath != "-") std::cout << "wrote metadata to " << opts.metadataPath << "\n";
    }

    // --- heavy footprints: identical to detect_min's -- ra/dec and the
    // forced-photometry columns are per-peak quantities, not per-pixel, so
    // there's nothing to add here. ---
    if (!opts.heavyPath.empty()) {
        std::ofstream out2(opts.heavyPath);
        out2 << "polarity,footprint_id,x,y,image,mask,variance\n";
        out2 << std::fixed << std::setprecision(6);
        int footprintId = 0;
        std::size_t totalPixels = 0;
        for (auto const& [fpSet, label, sign] : out.polarityResults) {
            for (auto const& fp : *fpSet->getFootprints()) {
                dc::detection::HeavyFootprint<dc::Pixel> heavy(*fp, out.maskedImage);
                auto imageArray = heavy.getImageArray();
                auto maskArray = heavy.getMaskArray();
                auto varianceArray = heavy.getVarianceArray();
                std::size_t i = 0;
                for (auto const& span : *fp->getSpans()) {
                    int y = span.getY();
                    for (int x = span.getX0(); x <= span.getX1(); ++x, ++i) {
                        out2 << label << "," << footprintId << "," << x << "," << y << "," << imageArray[i] << ","
                             << maskArray[i] << "," << varianceArray[i] << "\n";
                    }
                }
                totalPixels += i;
                ++footprintId;
            }
        }
        if (!opts.quiet) std::cout << "wrote " << totalPixels << " pixel(s) across " << totalFootprints
                                    << " heavy footprint(s) to " << opts.heavyPath << "\n";
    }

    if (!opts.quiet) {
        std::cout << std::fixed << std::setprecision(2);
        std::size_t shown = 0;
        for (auto const& [fpSet, label, sign] : out.polarityResults) {
            for (auto const& fp : *fpSet->getFootprints()) {
                auto bbox = fp->getBBox();
                for (auto const& peak : fp->getPeaks()) {
                    if (shown >= 20) break;
                    lsst::geom::SpherePoint sky = wcs->pixelToSky(lsst::geom::Point2D(peak.getFx(), peak.getFy()));
                    ForcedPhotometry phot = computeForcedPhotometry(
                        exposure, lsst::geom::Point2D(peak.getIx(), peak.getIy()));
                    std::cout << "  [" << label << "] footprint area=" << fp->getArea() << " bbox=[" << bbox.getMinX()
                              << "," << bbox.getMinY() << " - " << bbox.getMaxX() << "," << bbox.getMaxY() << "]"
                              << "  peak=(" << peak.getIx() << "," << peak.getIy() << ") value=" << peak.getPeakValue()
                              << " ra=" << sky.getRa().asDegrees() << " dec=" << sky.getDec().asDegrees()
                              << " mag=" << phot.mag << "\n";
                    ++shown;
                }
                if (shown >= 20) break;
            }
            if (shown >= 20) break;
        }
        if (shown >= 20) {
            std::cout << "  ... (" << totalPeaks - shown << " more, truncated -- use --csv for the full list)\n";
        }
    }
    return 0;
}
