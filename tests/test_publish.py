import crossmatch_helpers as h
import numpy as np
import pytest
from click.testing import CliRunner
from sqlalchemy.orm import Session

from deep_asteroids.cli import main
from deep_asteroids.database import create_db
from deep_asteroids.ingest.fit import tai_to_utc_isot, utc_to_tai
from deep_asteroids.publish import ades
from deep_asteroids.publish.vetting import clear_putative_real, current_statuses, result_ids_for, set_status

N = h.N_EXPOSURES
TRACK = {"ra": 215.0, "dec": -13.0, "vra": 0.2, "vdec": 0.05}


@pytest.fixture
def session(db_url):
    with Session(create_db()) as session:
        yield session


def _tracklet(session, result):
    from find_asteroids.models import Tracklet
    from sqlalchemy import select

    t = session.scalars(select(Tracklet).where(Tracklet.result_id == result.id)).one()
    return (t.vra, t.vdec, t.ra_0, t.dec_0)


def _gathered(session, result):
    from find_asteroids.models import Gathered
    from sqlalchemy import select

    g = session.execute(select(Gathered.time, Gathered.ra, Gathered.dec, Gathered.mag)
                        .where(Gathered.result_id == result.id)).all()
    return [[np.nan if p[i] is None else p[i] for p in g] for i in range(4)]


def test_tai_to_utc_round_trips():
    t = h.EXPOSURES_TAI[0]
    (iso,) = tai_to_utc_isot(t)
    from astropy.time import Time

    assert float(utc_to_tai(Time(iso, format="isot", scale="utc").mjd)) == pytest.approx(t, abs=1e-8)


def test_observing_sequence_ignores_points_further_than_1_arcsec(session):
    h.add_definition(session, "run")
    (r,) = h.add_run(session, "run", [TRACK])
    # first two and last exposure are 5" off the track: the sequence is exposures 2..N-2
    h.add_gathered(session, r, [5.0, 5.0] + [0.0] * (N - 3) + [5.0], mags=[20.0 + i for i in range(N)])
    t0, t1, n_in, mag = ades.observing_sequence(_tracklet(session, r), _gathered(session, r))
    assert (t0, t1, n_in) == (h.EXPOSURES_TAI[2], h.EXPOSURES_TAI[N - 2], N - 3)
    assert mag == pytest.approx(np.median([20.0 + i for i in range(2, N - 1)]))


def test_observing_sequence_needs_two_distinct_times(session):
    h.add_definition(session, "run")
    (r,) = h.add_run(session, "run", [TRACK])
    h.add_gathered(session, r, [0.0] + [5.0] * (N - 1))
    t0, t1, n_in, _ = ades.observing_sequence(_tracklet(session, r), _gathered(session, r))
    assert (t0, t1, n_in) == (None, None, 1)
    assert ades.observing_sequence(_tracklet(session, r), [[], [], [], []])[:3] == (None, None, 0)


def test_interpolate_gives_four_equally_spaced_points_on_the_track(session):
    h.add_definition(session, "run")
    (r,) = h.add_run(session, "run", [TRACK])
    t, ra, dec = ades.interpolate(_tracklet(session, r), h.EXPOSURES_TAI[1], h.EXPOSURES_TAI[7])
    assert len(t) == 4 and t[0] == h.EXPOSURES_TAI[1] and t[-1] == h.EXPOSURES_TAI[7]
    assert np.allclose(np.diff(t), (t[-1] - t[0]) / 3)
    assert np.allclose(ra, 215.0 + 0.2 * (t - h.T_REF), atol=1e-9)
    assert np.allclose(dec, -13.0 + 0.05 * (t - h.T_REF), atol=1e-9)


def test_interpolate_across_ra_zero(session):
    h.add_definition(session, "run")
    (r,) = h.add_run(session, "run", [{"ra": 0.0001, "dec": -13.0, "vra": -0.2, "vdec": 0.0}])
    _, ra, _ = ades.interpolate(_tracklet(session, r), h.EXPOSURES_TAI[0], h.EXPOSURES_TAI[-1])
    assert ra.min() >= 0 and ra.max() < 360 and ra.max() > 359  # wrapped, not negative


def test_track_id_is_eight_characters_and_unique():
    ids = {ades.track_id(i) for i in (1, 35, 36, 73_600_000)}
    assert len(ids) == 4 and all(len(i) == 8 and i.isalnum() for i in ids)
    assert ades.track_id(36) == "D0000010"


def test_vetting_newest_label_wins_and_clear_never_downgrades(session):
    h.add_definition(session, "run")
    a, b, c = h.add_run(session, "run", [TRACK] * 3)
    set_status(session, [a.id], "cleared")
    set_status(session, [a.id, b.id], "vetted", vetter="me")
    set_status(session, [a.id], "cleared")
    assert current_statuses(session) == {a.id: "cleared", b.id: "vetted"}
    with pytest.raises(ValueError):
        set_status(session, [a.id], "rejected")

    class Row:
        def __init__(self, result_id, putative_real):
            self.result_id, self.putative_real = result_id, putative_real

    assert clear_putative_real(session, [Row(a.id, True), Row(b.id, True), Row(c.id, True), Row(99, False)]) == (1, 2)
    assert current_statuses(session)[c.id] == "cleared" and current_statuses(session)[b.id] == "vetted"
    with pytest.raises(LookupError):
        result_ids_for(session, "run", [0, 17])


def test_collect_exports_only_vetted_and_reports_skips(session):
    h.add_definition(session, "run")
    vetted, cleared, unlabeled, thin = h.add_run(session, "run", [TRACK] * 4)
    for r in (vetted, cleared, unlabeled):
        h.add_gathered(session, r, [0.0] * N, mags=[22.0] * N)
    h.add_gathered(session, thin, [0.0] + [5.0] * (N - 1))
    set_status(session, [vetted.id, thin.id], "vetted")
    set_status(session, [cleared.id], "cleared")

    s = ades.collect(session, ["run"])
    assert [r.result_id for r in s.exported] == [vetted.id]
    assert [(n, why.startswith("observing sequence needs")) for _, n, why in s.skipped] == [(thin.result_num, True)]
    assert [r.result_id for r in ades.collect(session, ["run"], include_cleared=True).exported] == [vetted.id, cleared.id]


def _match(session, result, source, sep, **identity):
    """A known tracklet of ``source`` and a crossmatch candidate linking it to ``result``."""
    from datetime import datetime

    from deep_asteroids.database.crossmatch import CrossmatchCandidate

    k = h.add_known(session, source, 215.0, -13.0, 0.2, 0.05, **identity)
    session.add(CrossmatchCandidate(
        result_id=result.id, known_tracklet_id=k.id, night=h.NIGHT, source=source, n_times=N, mean_sep_arcsec=sep,
        min_sep_arcsec=sep, max_sep_arcsec=sep, total_sep_arcsec=sep * N, velocity_diff=0.0,
        created_at=datetime(2026, 1, 1)))
    session.flush()


def _vetted_results(session, k):
    h.add_definition(session, "run")
    rs = h.add_run(session, "run", [TRACK] * k)
    for r in rs:
        h.add_gathered(session, r, [0.0] * N, mags=[22.0] * N)
    set_status(session, [r.id for r in rs], "vetted")
    return rs


def test_mpchecker_match_assigns_perm_and_prov_id(session):
    near, far, none = _vetted_results(session, 3)
    _match(session, near, "mpchecker", 0.5, permid="1234", provid="1990 AB1")
    _match(session, far, "mpchecker", 5.0, permid="99")  # outside the known radius: not a match
    s = ades.collect(session, ["run"])
    by_num = {r.result_num: r for r in s.exported}
    assert (by_num[near.result_num].perm_id, by_num[near.result_num].prov_id) == ("1234", "1990 AB1")
    assert (by_num[far.result_num].perm_id, by_num[none.result_num].prov_id) == (None, None)
    rows = [line.split("|") for line in ades.format_psv(s.exported).splitlines() if line.startswith("1234|")]
    assert len(rows) == 4 and rows[0][:2] == ["1234", "1990 AB1"] and len(rows[0][2]) == 8  # trkSub always set


def test_result_matching_two_known_objects_is_skipped_as_ambiguous(session):
    (r,) = _vetted_results(session, 1)
    _match(session, r, "mpchecker", 0.5, permid="1")
    _match(session, r, "mpchecker", 1.0, permid="2")
    s = ades.collect(session, ["run"])
    assert not s.exported and "ambiguous" in s.skipped[0][2]


@pytest.mark.parametrize("source", ["mpc_linked", "mpc_observation"])
def test_result_matching_an_existing_mpc_tracklet_is_never_exported(session, source):
    submitted, other = _vetted_results(session, 2)
    _match(session, submitted, source, 1.0, trkid="K19A001", provid="2019 AA1")
    _match(session, other, source, 4.0)  # too far to be the same object
    s = ades.collect(session, ["run"])
    assert [r.result_num for r in s.exported] == [other.result_num]
    assert "already submitted" in s.skipped[0][2] and "K19A001" in s.skipped[0][2]
    assert [r.result_num for r in ades.collect(session, ["run"], any_status=True).exported] == [other.result_num]


def test_any_status_and_result_nums(session):
    a, b = _vetted_results(session, 2)
    set_status(session, [a.id], "cleared")  # newest label is no longer vetted
    assert [r.result_num for r in ades.collect(session, ["run"]).exported] == [b.result_num]
    assert len(ades.collect(session, ["run"], any_status=True).exported) == 2
    assert [r.result_num for r in ades.collect(session, ["run"], any_status=True, result_nums=[a.result_num]).exported] \
        == [a.result_num]


def test_psv_has_placeholder_uncertainties_and_utc_times(session):
    h.add_definition(session, "run")
    vetted, nomag = h.add_run(session, "run", [TRACK] * 2)
    h.add_gathered(session, vetted, [0.0] * N, mags=[22.0] * N)
    h.add_gathered(session, nomag, [0.0] * N)
    set_status(session, [vetted.id, nomag.id], "vetted")

    text = ades.format_psv(ades.collect(session, ["run"]).exported)
    lines = text.splitlines()
    assert "! mpcCode W84" in lines and "! name Steven Stetzler" in lines and "! name S. Stetzler" in lines
    assert "! name NSF Víctor M. Blanco 4-meter Telescope" in lines and "! astrometry LSST Science Pipelines" in lines
    assert "# observers" not in lines  # TODO: names from the proposal
    header = lines.index("|".join(ades.COLUMNS))
    assert ades.COLUMNS[:3] == ("permID", "provID", "trkSub")
    rows = [dict(zip(ades.COLUMNS, line.split("|"))) for line in lines[header + 1:]]
    assert len(rows) == 8 and {len(line.split("|")) for line in lines[header + 1:]} == {len(ades.COLUMNS)}
    first = rows[0]
    assert (first["band"], first["fltr"], first["photCat"]) == ("r", "VR", "PS1_DR1")
    assert (first["rmsRA"], first["rmsDec"]) == ("NULL", "NULL")  # fails validation by design (#46)
    assert (first["stn"], first["mode"], first["astCat"]) == ("W84", "CCD", "Gaia3")
    assert first["mag"] == "22.00"
    assert first["obsTime"].endswith("Z") and first["obsTime"].startswith("2019-04-0")
    assert len(first["trkSub"]) == 8 and len({r["trkSub"] for r in rows[:4]}) == 1
    assert (rows[4]["mag"], rows[4]["band"], rows[4]["fltr"], rows[4]["photCat"]) == ("", "", "", "")  # no magnitude: no band/photCat


def test_cli(db_url, tmp_path):
    runner = CliRunner()
    with Session(create_db()) as session:
        h.add_definition(session, "run")
        r1, r2 = h.add_run(session, "run", [TRACK] * 2)
        for r in (r1, r2):
            h.add_gathered(session, r, [0.0] * N, mags=[22.0] * N)
        session.commit()
    out = runner.invoke(main, ["vet", "mark", "--run-id", "run", "--result-num", "0", "--status", "vetted",
                               "--vetter", "me"])
    assert out.exit_code == 0 and "labeled 1 result(s) vetted" in out.output, out.output
    assert runner.invoke(main, ["vet", "mark", "--run-id", "run", "--result-num", "9",
                                "--status", "vetted"]).exit_code != 0
    assert runner.invoke(main, ["vet", "list"]).output.startswith("run|0|vetted|me|")

    path = tmp_path / "out.psv"
    out = runner.invoke(main, ["publish", "ades", "--run-id", "run", "--output", str(path)])
    assert out.exit_code == 0 and "1 result(s) exported" in out.output, out.output
    assert path.read_text().count("NULL|NULL") == 4
    mapping = (tmp_path / "out.psv.map.csv").read_text().splitlines()
    assert mapping[0] == "trkSub,run_id,result_num,result_id" and mapping[1].split(",")[1:3] == ["run", "0"]


def _written(session, tmp_path, **header):
    from deep_asteroids.publish.ades import write_files

    path = tmp_path / "out.psv"
    write_files(ades.collect(session, ["run"]), path.as_posix(), **header)
    return path


def test_omit_rms_drops_the_columns(session, tmp_path):
    _vetted_results(session, 1)
    assert "rmsRA" in _written(session, tmp_path).read_text(encoding="utf-8")
    text = _written(session, tmp_path, omit_rms=True).read_text(encoding="utf-8")
    assert "rmsRA" not in text and "rmsDec" not in text and "NULL" not in text


def test_observers_block_when_given(session, tmp_path):
    _vetted_results(session, 1)
    text = _written(session, tmp_path, observers=["A. Observer", "B. Observer"]).read_text(encoding="utf-8")
    assert "# observers\n! name A. Observer\n! name B. Observer\n# measurers" in text


def test_the_ades_validator_accepts_the_file_once_uncertainties_are_omitted_and_rejects_NULL(session, tmp_path):
    pytest.importorskip("ades")
    from deep_asteroids.publish.validate import validate_psv

    _vetted_results(session, 2)
    ok, output = validate_psv(_written(session, tmp_path, omit_rms=True))
    assert ok, output
    ok, output = validate_psv(_written(session, tmp_path))  # rmsRA/rmsDec = NULL
    assert not ok, output
