import crossmatch_helpers as h
import numpy as np
import pytest
from sqlalchemy.orm import Session

from deep_asteroids.crossmatch.match import crossmatch_results
from deep_asteroids.crossmatch.uncertainty import (
    ResidualRow,
    bin_residuals_by_magnitude,
    median_mag_by_object,
    nightly_offsets,
    per_object,
    percentiles,
    position_residuals,
    summarize,
    time_offset_scan,
    write_residuals_csv,
    write_time_offset_csv,
    zero_crossing,
)
from deep_asteroids.database import create_db

V = {"vra": 0.2, "vdec": 0.05}


@pytest.fixture
def session(db_url):
    with Session(create_db()) as session:
        yield session


def _setup(session, offsets_arcsec, mags=None, permid="12345", east=0.0, north=0.0):
    """One run, one result, one numbered known object at ``east``/``north`` offset from it, with the
    result's gathered points offset north by ``offsets_arcsec`` from the object's own track."""
    h.add_definition(session, "run")
    ra, dec = h.offset(*h.BASE, east, north)
    (result,) = h.add_run(session, "run", [{"ra": ra, "dec": dec, **V}])
    h.add_gathered(session, result, offsets_arcsec, mags=mags, ra=ra, dec=dec, **V)
    known = h.add_known(session, "mpchecker", *h.BASE, V["vra"], V["vdec"], permid=permid)
    crossmatch_results(session)
    return result, known


def test_residuals_are_measured_against_the_known_tracklets_own_prediction(session):
    offsets = [0.3] * h.N_EXPOSURES  # every gathered point 0.3" north of the object's own track
    _result, known = _setup(session, offsets)
    rows = position_residuals(session)
    assert len(rows) == h.N_EXPOSURES
    assert all(r.known_tracklet_id == known.id for r in rows)
    assert all(abs(r.dra_arcsec) < 1e-6 for r in rows)
    assert all(r.ddec_arcsec == pytest.approx(0.3, abs=1e-6) for r in rows)


def test_unnumbered_objects_are_excluded(session):
    h.add_definition(session, "run")
    (result,) = h.add_run(session, "run", [{"ra": h.BASE[0], "dec": h.BASE[1], **V}])
    h.add_gathered(session, result, [0.0] * h.N_EXPOSURES, ra=h.BASE[0], dec=h.BASE[1], **V)
    h.add_known(session, "mpchecker", *h.BASE, V["vra"], V["vdec"], permid=None, provid="unnumbered")
    crossmatch_results(session)
    assert position_residuals(session) == []


def test_detections_beyond_the_detection_radius_are_dropped(session):
    # 10 of the 10 exposures start at 0.5" (inside the 1" default); push half out past 1"
    offsets = [0.5] * h.N_EXPOSURES
    offsets[0] = 1.5
    _result, known = _setup(session, offsets)
    rows = position_residuals(session, detection_radius_arcsec=1.0)
    assert len(rows) == h.N_EXPOSURES - 1
    assert all(r.ddec_arcsec == pytest.approx(0.5, abs=1e-6) for r in rows)


def test_match_radius_excludes_a_known_tracklet_too_far_from_any_result(session):
    _result, known = _setup(session, [0.0] * h.N_EXPOSURES, east=10.0)  # 10" away: beyond the 2" match radius
    assert position_residuals(session) == []


def test_median_mag_by_object_ignores_detections_with_no_magnitude(session):
    mags = [20.0, 21.0, 22.0] + [None] * (h.N_EXPOSURES - 3)
    _result, known = _setup(session, [0.0] * h.N_EXPOSURES, mags=mags)
    rows = position_residuals(session)
    by_object = median_mag_by_object(rows)
    assert by_object == {known.id: pytest.approx(21.0)}


def test_write_residuals_csv_round_trips(session, tmp_path):
    _result, known = _setup(session, [0.2] * h.N_EXPOSURES, mags=[21.0] * h.N_EXPOSURES)
    rows = position_residuals(session)
    out = write_residuals_csv(rows, tmp_path / "residuals.csv")
    lines = out.read_text().splitlines()
    assert lines[0] == "known_tracklet_id,result_id,night,permid,time,mag,dra_arcsec,ddec_arcsec"
    assert len(lines) == 1 + len(rows)
    assert str(known.id) in lines[1].split(",")


def test_night_filter(session):
    _result, known = _setup(session, [0.1] * h.N_EXPOSURES)
    assert position_residuals(session, nights=[h.NIGHT + 1]) == []
    assert len(position_residuals(session, nights=[h.NIGHT])) == h.N_EXPOSURES


def _row(kt_id, dra, ddec=0.0):
    return ResidualRow(known_tracklet_id=kt_id, result_id=0, night=h.NIGHT, permid="1", time=0.0, mag=None,
                       dra_arcsec=dra, ddec_arcsec=ddec)


def test_bin_residuals_by_magnitude_bins_on_the_objects_own_median_mag():
    # object 1 (mag 20): 25 detections with a mix of residuals -- median 0, MAD-sigma easy to hand-check
    bright = [_row(1, d) for d in [-0.1] * 12 + [0.1] * 12 + [0.0]]
    # object 2 (mag 22.5, same bin as a 0.5-wide bin starting at 22 would end at 22.5 -- place well inside the next bin)
    faint = [_row(2, d) for d in [-1.0] * 10 + [1.0] * 10 + [0.0]]
    rows = bright + faint
    by_object = {1: 20.0, 2: 22.5}
    bins = bin_residuals_by_magnitude(rows, by_object, bin_width=0.5, min_n=5)
    by_lo = {round(b[0], 2): b for b in bins}
    assert 20.0 in by_lo and 22.5 in by_lo
    lo, hi, n, median, sigma, median_dd, sigma_dd = by_lo[20.0]
    assert n == 25 and median == pytest.approx(0.0) and sigma == pytest.approx(0.1 * 1.4826)
    assert median_dd == pytest.approx(0.0) and sigma_dd == pytest.approx(0.0)
    *_, n2, median2, sigma2, _, _ = by_lo[22.5]
    assert n2 == 21 and median2 == pytest.approx(0.0) and sigma2 == pytest.approx(1.0 * 1.4826)


def test_bin_residuals_by_magnitude_drops_sparse_bins():
    rows = [_row(1, 0.0) for _ in range(3)]
    assert bin_residuals_by_magnitude(rows, {1: 20.0}, bin_width=0.5, min_n=5) == []


def test_bin_residuals_by_magnitude_skips_objects_with_no_magnitude():
    rows = [_row(1, 0.0)] * 10
    assert bin_residuals_by_magnitude(rows, {}, bin_width=0.5, min_n=5) == []


def test_time_offset_scan_shifts_ddec_by_vdec_times_the_offset(session):
    # the gathered points sit exactly on the known object's own track: zero residual at offset 0
    _result, known = _setup(session, [0.0] * h.N_EXPOSURES)
    offsets = [0.0, 1.0, -1.0]
    rows = time_offset_scan(session, offsets)
    assert [r.offset_seconds for r in rows] == offsets
    assert all(r.n == h.N_EXPOSURES for r in rows)
    by_offset = {r.offset_seconds: r for r in rows}
    assert by_offset[0.0].median_dra_arcsec == pytest.approx(0.0, abs=1e-9)
    assert by_offset[0.0].median_ddec_arcsec == pytest.approx(0.0, abs=1e-9)
    assert by_offset[0.0].std_dra_arcsec == pytest.approx(0.0, abs=1e-9)
    # ddec = obs - pred(t + offset): a positive offset moves the prediction forward along vdec,
    # so the residual shifts by -vdec * offset_days
    expected = -V["vdec"] * (1.0 / 86400.0) * 3600.0
    assert by_offset[1.0].median_ddec_arcsec == pytest.approx(expected, rel=1e-6)
    assert by_offset[-1.0].median_ddec_arcsec == pytest.approx(-expected, rel=1e-6)


def test_time_offset_scan_emits_a_nan_row_when_nothing_is_kept(session):
    # a zero detection radius ("< 0") keeps nothing, even at the exact track -- the row is still
    # emitted, with n=0 and NaN stats
    _result, known = _setup(session, [0.0] * h.N_EXPOSURES)
    rows = time_offset_scan(session, [0.0], detection_radius_arcsec=0.0)
    assert rows[0].n == 0
    assert np.isnan(rows[0].median_dra_arcsec) and np.isnan(rows[0].std_ddec_arcsec)


def test_write_time_offset_csv_round_trips(session, tmp_path):
    _result, known = _setup(session, [0.0] * h.N_EXPOSURES)
    rows = time_offset_scan(session, [0.0, 0.5])
    out = write_time_offset_csv(rows, tmp_path / "time_offset.csv")
    lines = out.read_text().splitlines()
    assert lines[0] == "offset_seconds,n,median_dra_arcsec,std_dra_arcsec,median_ddec_arcsec,std_ddec_arcsec"
    assert len(lines) == 1 + len(rows)


def test_nightly_offsets_are_signed_result_minus_ephemeris_and_match_the_crossmatch_separation(session):
    _result, known = _setup(session, [0.0] * h.N_EXPOSURES, east=0.6, north=-0.8)  # result 0.6" E, 0.8" S of the object
    (row,) = nightly_offsets(session)
    assert row.known_tracklet_id == known.id and row.permid == "12345"
    assert row.mean_dra_arcsec == pytest.approx(0.6, abs=1e-3)
    assert row.mean_ddec_arcsec == pytest.approx(-0.8, abs=1e-3)
    # the tracklets are parallel, so the offset is constant and its magnitude is the crossmatch's separation
    assert np.hypot(row.mean_dra_arcsec, row.mean_ddec_arcsec) == pytest.approx(row.mean_sep_arcsec, abs=1e-3)


def test_nightly_offsets_keep_only_the_closest_result_per_object_night(session):
    h.add_definition(session, "run")
    near = h.offset(*h.BASE, 0.2, 0.0)
    far = h.offset(*h.BASE, 1.0, 0.0)
    near_result, far_result = h.add_run(session, "run", [{"ra": near[0], "dec": near[1], **V},
                                                         {"ra": far[0], "dec": far[1], **V}])
    h.add_known(session, "mpchecker", *h.BASE, V["vra"], V["vdec"], permid="12345")
    crossmatch_results(session)
    (row,) = nightly_offsets(session)
    assert row.result_id == near_result.id
    assert row.mean_dra_arcsec == pytest.approx(0.2, abs=1e-3)


def test_nightly_offsets_exclude_unnumbered_objects_and_far_matches(session):
    _setup(session, [0.0] * h.N_EXPOSURES, east=10.0)
    assert nightly_offsets(session) == []


def test_per_object_groups_nights_by_permid(session):
    _setup(session, [0.0] * h.N_EXPOSURES, east=0.3)
    rows = nightly_offsets(session)
    assert per_object(rows, "mean_dra_arcsec") == {"12345": [pytest.approx(0.3, abs=1e-3)]}


def test_summarize_clips_outliers_out_of_the_clipped_mean_only():
    rng = np.random.default_rng(1)
    v = np.concatenate([rng.normal(1.0, 0.1, 2000), [50.0]])
    s = summarize(v, n_boot=50)
    assert s["n"] == 2001 and 1 <= s["n_clipped"] <= 15  # the outlier, plus a few genuine tail points
    assert s["mean"] > 1.01  # dragged by the outlier
    assert s["clipped_mean"] == pytest.approx(1.0, abs=0.01)
    assert s["median"] == pytest.approx(1.0, abs=0.01)
    assert s["se_clipped_mean"] == pytest.approx(0.1 / np.sqrt(2000), rel=0.1)
    assert s["se_median"] == pytest.approx(1.2533 * 0.1 / np.sqrt(2000), rel=0.3)


def test_percentiles_of_a_rayleigh_distribution_follow_its_scale():
    rng = np.random.default_rng(2)
    sep = np.hypot(rng.normal(0, 0.1, 20000), rng.normal(0, 0.1, 20000))
    pc = percentiles(sep, n_boot=30)
    assert pc[50.0][0] == pytest.approx(1.1774 * 0.1, rel=0.03)
    assert pc[68.27][0] == pytest.approx(1.5096 * 0.1, rel=0.03)
    assert pc[95.0][0] == pytest.approx(2.4477 * 0.1, rel=0.03)
    assert all(se > 0 for _, se in pc.values())


def _setup_sources(session):
    """One result with an mpchecker ephemeris, a submitted-observation fit, a synthetic primary and a
    synthetic binary companion all on top of it."""
    h.add_definition(session, "run")
    (result,) = h.add_run(session, "run", [{"ra": h.BASE[0], "dec": h.BASE[1], **V}])
    h.add_gathered(session, result, [0.0] * h.N_EXPOSURES, ra=h.BASE[0], dec=h.BASE[1], **V)
    args = (*h.BASE, V["vra"], V["vdec"])
    h.add_known(session, "mpchecker", *args, permid="1", deep_db_mpc_object_id=1)
    h.add_known(session, "mpc_linked", *args, permid="2")
    h.add_known(session, "synthetic", *args, synthetic_source="tno", orbit_id=7, component="primary")
    h.add_known(session, "synthetic", *args, synthetic_source="tno", orbit_id=8, component="companion")
    crossmatch_results(session, sources=("mpchecker", "mpc_linked", "synthetic"))


def test_source_selects_which_known_tracklets_are_compared(session):
    _setup_sources(session)
    assert {r.permid for r in nightly_offsets(session)} == {"1"}  # default: the real objects' ephemerides
    assert {r.permid for r in nightly_offsets(session, source="mpchecker")} == {"1"}
    assert {r.permid for r in nightly_offsets(session, source="mpc_linked")} == {"2"}
    # a synthetic object is identified by its orbit; binary-derived rows are left out
    assert {r.permid for r in nightly_offsets(session, source="synthetic")} == {"tno:7"}
    assert {r.permid for r in position_residuals(session, source="synthetic")} == {"tno:7"}
    assert len(position_residuals(session, source="synthetic")) == h.N_EXPOSURES


def test_unknown_source_is_rejected(session):
    with pytest.raises(ValueError, match="source must be one of"):
        nightly_offsets(session, source="bogus")


def test_zero_crossing_finds_the_shift_that_zeroes_a_linear_median_curve():
    offsets = np.arange(-5.0, 5.01, 0.1)
    slope, at_zero, zero = zero_crossing(offsets, -0.04 + 0.01 * offsets)  # a -0.04" offset, moving 0.01"/s
    assert slope == pytest.approx(0.01) and at_zero == pytest.approx(-0.04) and zero == pytest.approx(4.0)
    assert np.isnan(zero_crossing(offsets, np.full_like(offsets, 0.3))[2])  # flat: no crossing
    assert np.isnan(zero_crossing([1.0], [0.2])[2])  # too few points
