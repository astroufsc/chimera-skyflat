# SPDX-FileCopyrightText: 2015-present Antonio Kanaan <kanaan@astro.ufsc.br>
# SPDX-License-Identifier: GPL-2.0-or-later

import json
import threading

import numpy as np
import pytest
from astropy.io import fits

from chimera_skyflat.controllers.autoskyflat import (
    AutoSkyFlat,
    SkyFlatRunningException,
)
from tests.chimera_skyflat.fakes import (
    COEFFICIENTS,
    ClockEvent,
    FakeCamera,
    FakeClock,
    FakeFilterWheel,
    FakeSite,
    FakeSky,
    FakeTelescope,
)

IDEAL = 25000.0


@pytest.fixture
def coefficients_file(tmp_path):
    path = tmp_path / "skyflat_coefficients.json"
    path.write_text(json.dumps(COEFFICIENTS))
    return path


def build(
    tmp_path,
    coefficients_file,
    alt0=-2.0,
    rate=-0.004,
    factor=1.0,
    real_waits=False,
    site_class=FakeSite,
    **config,
):
    """An AutoSkyFlat wired to the fakes, plus the fakes themselves.

    Waits move the fake clock instead of the wall clock, so a controller
    that waits for the sky to dim makes progress here too.
    """
    clock = FakeClock()
    site = site_class(clock, alt0=alt0, rate=rate)
    sky = FakeSky(site, COEFFICIENTS, factor=factor)
    camera = FakeCamera(clock, sky, tmp_path)
    wheel = FakeFilterWheel()
    telescope = FakeTelescope()

    flat = AutoSkyFlat()
    flat["coefficients_file"] = str(coefficients_file)
    flat["ideal_counts"] = IDEAL
    flat["sun_alt_hi"] = -1
    flat["sun_alt_low"] = -20
    flat["exptime_max"] = 300
    flat["tracking"] = True
    for key, value in config.items():
        flat[key] = value

    flat._get_site = lambda: site
    flat._get_cam = lambda: camera
    flat._get_filter_wheel = lambda: wheel
    flat._get_tel = lambda: telescope

    if not real_waits:
        flat._abort = ClockEvent(clock)

    events = []
    flat.expose_complete = lambda *args: events.append(args)

    return flat, dict(
        clock=clock,
        site=site,
        sky=sky,
        camera=camera,
        wheel=wheel,
        telescope=telescope,
        events=events,
    )


#
# sun altitude normalisation
#


def test_sky_level_returns_plain_float(tmp_path):
    """A numpy.float64 in the expose_complete payload is silently dropped."""
    path = tmp_path / "flat.fits"
    fits.PrimaryHDU(np.full((8, 8), 1000.0, dtype=np.float32)).writeto(path)

    level = AutoSkyFlat.get_sky_level.func(None, str(path), None)

    assert type(level) is float
    assert level == 1000.0


def test_dusk_and_dawn_come_from_the_sun_not_the_wall_clock(
    tmp_path, coefficients_file
):
    """Simulated time moves the sky, not localtime(), so dusk comes from the sun."""
    dusk, _ = build(tmp_path, coefficients_file, rate=-0.004)
    dawn, _ = build(tmp_path, coefficients_file, rate=+0.004)

    assert dusk._sun_track()[2] is True
    assert dawn._sun_track()[2] is False


def test_the_sun_readings_never_call_sunpos(tmp_path, coefficients_file):
    """sunpos() returns a Position the bus cannot encode; the fake site has none."""
    flat, fakes = build(tmp_path, coefficients_file)

    assert not hasattr(fakes["site"], "sunpos")
    altitude, rate, dusk = flat._sun_track()
    assert altitude == pytest.approx(-2.0, abs=0.5)
    assert rate < 0 and dusk is True
    flat_az = (fakes["site"].sun_azimuth() + 180.0) % 360.0
    assert flat.get_flats("CLEAR", n_flats=2) == 2
    assert fakes["telescope"].az == pytest.approx(flat_az)


#
# exposure time calculator
#


def test_computed_exposure_reaches_the_ideal_counts(tmp_path, coefficients_file):
    flat, fakes = build(tmp_path, coefficients_file, alt0=-6.0)
    flat._load_coefficients("CLEAR")

    exptime, expected = flat.compute_sky_flat_time()

    # what the sky really delivers in that time, integrated
    delivered = fakes["sky"].counts(fakes["clock"].now, exptime)
    assert expected == pytest.approx(IDEAL, rel=0.02)
    assert delivered == pytest.approx(IDEAL, rel=0.02)


def test_the_computed_exposure_time_is_a_plain_float(tmp_path, coefficients_file):
    """np.exp() yields a numpy scalar, which msgspec cannot encode."""
    flat, _ = build(tmp_path, coefficients_file, alt0=-6.0)
    flat._load_coefficients("CLEAR")

    exptime, expected = flat.compute_sky_flat_time()

    assert type(exptime) is float
    assert type(expected) is float


def test_the_calculator_does_not_poll_the_sun_once_per_increment(
    tmp_path, coefficients_file
):
    """A 0.2 s increment over a 300 s frame is 1500 bus round-trips."""
    flat, fakes = build(tmp_path, coefficients_file, alt0=-9.0)
    flat._load_coefficients("CLEAR")

    flat.compute_sky_flat_time()

    assert fakes["site"].sunpos_calls <= 4


def test_dusk_gives_up_when_the_sky_is_past_exptime_max(tmp_path, coefficients_file):
    flat, _ = build(tmp_path, coefficients_file, alt0=-16.0, exptime_max=10)
    flat._load_coefficients("HBETA")

    assert flat.compute_sky_flat_time() is False


def test_dawn_waits_instead_of_giving_up(tmp_path, coefficients_file):
    """At dawn the sky brightens, so waiting fixes a too-long exposure."""
    flat, fakes = build(
        tmp_path, coefficients_file, alt0=-16.0, rate=+0.02, exptime_max=30
    )
    flat._load_coefficients("CLEAR")

    exptime, _ = flat.compute_sky_flat_time()

    assert 0 < exptime <= 30


#
# model correction
#


@pytest.mark.parametrize("factor", [0.25, 0.5, 2.0, 4.0])
def test_the_correction_converges_without_ringing(tmp_path, coefficients_file, factor):
    """The correction converges instead of ringing around ideal_counts while
    the sky dims by a factor of a few per frame."""
    flat, fakes = build(tmp_path, coefficients_file, factor=factor)

    taken = flat.get_flats("CLEAR", n_flats=8)

    levels = [level for *_, level in fakes["events"]]
    errors = [level - IDEAL for level in levels]
    assert taken == 8
    # after the blind first frame the error crosses the target at most once
    # and never grows
    crossings = sum(1 for a, b in zip(errors, errors[1:]) if a * b < 0)
    assert crossings <= 1, f"ringing: {levels}"
    assert all(abs(b) <= abs(a) + 0.05 * IDEAL for a, b in zip(errors, errors[1:])), (
        f"diverging: {levels}"
    )
    # and it settles on the target
    for level in levels[3:]:
        assert level == pytest.approx(IDEAL, rel=0.25), f"not converged: {levels}"


def test_the_correction_can_move_a_model_dominated_by_its_bias(
    tmp_path, coefficients_file
):
    """A large bias term must not freeze the correction: the gain scales the
    whole rate, bias included."""
    flat, _ = build(tmp_path, coefficients_file)
    flat.scale, flat.slope, flat.bias = 2442.0, 52.53, 100.0

    faint = -6.59  # where the sky term was 1.8 counts/s against a bias of 100
    assert flat._sky_rate(faint, model_gain=0.1) == pytest.approx(
        flat._sky_rate(faint, model_gain=1.0) * 0.1
    )


def test_the_correction_is_damped_not_proportional(tmp_path, coefficients_file):
    flat, _ = build(tmp_path, coefficients_file, correction_damping=0.5)

    # 4x the expectation: unit gain takes all of it, damping its square root
    assert flat._correct_model(1.0, 4 * IDEAL, IDEAL)[0] == pytest.approx(2.0)
    assert flat._correct_model(1.0, IDEAL / 4, IDEAL)[0] == pytest.approx(0.5)

    # until a frame lands on target the model takes the whole ratio
    assert flat._correct_model(1.0, 4 * IDEAL, IDEAL, calibrated=False)[0] == (
        pytest.approx(4.0)
    )


def test_a_single_wild_frame_cannot_run_away_with_the_model(
    tmp_path, coefficients_file
):
    flat, _ = build(tmp_path, coefficients_file)

    # a cloud or a bad readout: clipped before damping
    assert flat._correct_model(1.0, 1e6 * IDEAL, IDEAL)[0] == pytest.approx(2.0)
    assert flat._correct_model(1.0, 0.0, IDEAL)[0] == 1.0


def test_the_exposure_time_cannot_jump_between_frames(tmp_path, coefficients_file):
    flat, _ = build(tmp_path, coefficients_file, max_exptime_step=1.5)

    exptime, expected = flat._clamp_exptime(90.0, IDEAL, last_exptime=10.0)

    assert exptime == pytest.approx(15.0)
    # the expectation follows the clamp, so the correction sees reachable counts
    assert expected == pytest.approx(IDEAL * 15.0 / 90.0)


def test_a_saturated_frame_is_not_published_nor_counted(tmp_path, coefficients_file):
    flat, fakes = build(tmp_path, coefficients_file, factor=4.0, max_counts=1.2 * IDEAL)

    taken = flat.get_flats("CLEAR", n_flats=3)

    levels = [level for *_, level in fakes["events"]]
    assert taken == 3 == len(levels)
    assert all(level <= 1.2 * IDEAL for level in levels)
    # discarded frames are exposed, just not counted
    assert len(fakes["camera"].exposures) > taken


#
# filter fallback
#


def test_dusk_walks_up_to_a_more_sensitive_filter(tmp_path, coefficients_file):
    flat, _ = build(tmp_path, coefficients_file)

    assert flat._next_filter("V", {"V"}, True, 0.0) == "R"
    assert flat._next_filter("R", {"R", "V"}, True, 0.0) == "B"
    assert flat._next_filter("CLEAR", {"CLEAR"}, True, 0.0) is None


def test_dawn_walks_down_to_a_less_sensitive_filter(tmp_path, coefficients_file):
    flat, _ = build(tmp_path, coefficients_file)

    assert flat._next_filter("CLEAR", {"CLEAR"}, False, 0.0) == "B"
    assert flat._next_filter("R", {"R", "CLEAR"}, False, 0.0) == "V"
    assert flat._next_filter("HBETA", {"HBETA"}, False, 0.0) is None


def test_a_too_long_exposure_at_dawn_walks_up_not_down(tmp_path, coefficients_file):
    """The walk direction follows the reason, not the twilight: needing more
    than exptime_max calls for a more sensitive filter at dawn too."""
    flat, fakes = build(tmp_path, coefficients_file, alt0=-6.0, rate=+0.004)

    # first call: "this filter cannot reach ideal_counts inside exptime_max"
    real = flat.compute_sky_flat_time
    calls = []

    def once_too_long(model_gain=1.0):
        calls.append(1)
        return False if len(calls) == 1 else real(model_gain)

    flat.compute_sky_flat_time = once_too_long

    flat.get_flats("V", n_flats=1)

    walked = [f for f in fakes["wheel"].moves if f != "V"]
    assert walked, f"no fallback happened: {fakes['wheel'].moves}"

    # ranked by the rate at this altitude: at -6 deg B is fainter than V
    # despite a 4x larger scale
    def rate(name, alt=-6.0):
        scale, slope, bias = COEFFICIENTS[name]
        return scale * np.exp(slope * np.radians(alt)) + bias

    assert rate(walked[0]) > rate("V"), (
        f"walked to {walked[0]}, which is FAINTER than V at this altitude"
    )


def test_the_dawn_wait_is_bounded_by_the_window_not_by_an_iteration_count(
    tmp_path, coefficients_file
):
    """At dawn the wait ends when the exposure fits or the window closes,
    not after a fixed max_wait_iter."""
    flat, fakes = build(
        tmp_path,
        coefficients_file,
        alt0=-7.0,
        rate=+0.02,
        exptime_max=30.0,
        max_wait_iter=1,  # would have given up almost immediately
        sun_alt_hi=0.0,
        sun_alt_low=-8.0,
    )
    flat._load_coefficients("CLEAR")

    computed = flat.compute_sky_flat_time()

    assert computed is not False, "gave up while the sun was still rising"
    exptime, _ = computed
    assert 0 < exptime <= 30.0


def test_the_dawn_wait_gives_up_once_the_window_closes(tmp_path, coefficients_file):
    """Past sun_alt_hi there is no flat left to take."""
    flat, _ = build(
        tmp_path,
        coefficients_file,
        alt0=+0.5,  # already above sun_alt_hi
        rate=+0.02,
        exptime_max=1e-6,  # nothing can fit
        sun_alt_hi=0.0,
    )
    flat._load_coefficients("HBETA")

    assert flat.compute_sky_flat_time() is False


def test_the_filter_walk_ranks_by_tonight_not_by_the_scale_term(
    tmp_path, coefficients_file
):
    """Filters cross as twilight fades, so rank by the rate at this altitude:
    ranking by scale sends the dusk walk from R to B, a longer exposure."""
    flat, _ = build(tmp_path, coefficients_file)

    assert flat._next_filter("R", {"R"}, True, 0.0) == "B"
    assert flat._next_filter("R", {"R"}, True, -5.0) == "CLEAR"
    assert flat._next_filter("V", {"V"}, True, -5.0) == "R"


def test_a_saturating_filter_at_dawn_steps_down_instead_of_stopping(
    tmp_path, coefficients_file
):
    """At dawn a too-short exposure steps to a less sensitive filter."""
    flat, fakes = build(
        tmp_path,
        coefficients_file,
        alt0=-2.0,
        rate=+0.004,
        exptime_min=2.0,
    )

    flat.get_flats("CLEAR", n_flats=2)

    assert fakes["wheel"].current != "CLEAR"
    assert [f for f in fakes["wheel"].moves if f != "CLEAR"], fakes["wheel"].moves


def test_the_fallback_can_be_turned_off(tmp_path, coefficients_file):
    flat, _ = build(tmp_path, coefficients_file, filter_fallback=False)

    assert flat._next_filter("V", {"V"}, True, 0.0) is None


def test_an_unknown_filter_is_reported_clearly(tmp_path, coefficients_file):
    flat, _ = build(tmp_path, coefficients_file)

    with pytest.raises(Exception, match="NOSUCHFILTER"):
        flat.get_flats("NOSUCHFILTER", n_flats=1)


#
# where the flats are shot
#


def test_the_flats_are_shot_at_the_anti_solar_point(tmp_path, coefficients_file):
    """The twilight gradient is smallest opposite the sun (arXiv:1407.8283)."""
    flat, fakes = build(tmp_path, coefficients_file, flat_alt=75)
    fakes["site"].azimuth = 296.0  # sun setting WNW

    flat._move_scope()

    assert (fakes["telescope"].alt, fakes["telescope"].az) == (75, pytest.approx(116.0))


def test_the_scope_follows_the_anti_solar_point_as_the_sun_moves(
    tmp_path, coefficients_file
):
    """The re-slew check measures against the anti-solar point of this moment."""
    flat, fakes = build(tmp_path, coefficients_file, flat_alt=75, flat_position_max=1)
    fakes["site"].azimuth = 296.0
    telescope = fakes["telescope"]

    flat._move_scope()
    assert telescope.slews == 1

    flat._move_scope()  # nothing moved, nothing to do
    assert telescope.slews == 1

    # ten degrees of azimuth at altitude 75 is 2.6 degrees on the sky, past
    # the tolerance; near the zenith the same ten degrees would not be
    fakes["site"].azimuth = 306.0
    flat._move_scope()

    assert telescope.slews == 2
    assert telescope.az == pytest.approx(126.0)


#
# window, aborts and re-entrancy
#


def test_flats_stop_when_the_sun_leaves_the_window(tmp_path, coefficients_file):
    flat, fakes = build(tmp_path, coefficients_file, alt0=-19.9, rate=-0.05)

    taken = flat.get_flats("CLEAR", n_flats=100)

    assert taken < 100
    assert not fakes["telescope"].tracking


def test_waiting_for_the_window_ends_on_abort(tmp_path, coefficients_file):
    """--stop reaches a run waiting for the window."""
    flat, _ = build(
        tmp_path, coefficients_file, alt0=+10.0, rate=-0.0001, real_waits=True
    )

    done, waiting = threading.Event(), threading.Event()

    class WatchedEvent(threading.Event):
        def wait(self, timeout=None):
            waiting.set()
            return super().wait(timeout)

    flat._abort = WatchedEvent()

    def run():
        flat.get_flats("CLEAR", n_flats=1)
        done.set()

    worker = threading.Thread(target=run, daemon=True)
    worker.start()
    # abort once the run is waiting: get_flats clears the flag on entry
    assert waiting.wait(5)
    flat.abort()

    assert done.wait(5), "abort did not interrupt the sun window wait"


def test_a_second_run_is_refused_while_one_is_in_progress(tmp_path, coefficients_file):
    """One set per camera: the scheduler can fork duplicate flat programs."""
    flat, _ = build(tmp_path, coefficients_file)
    started, release = threading.Event(), threading.Event()

    original = flat._take_image

    def blocking_take_image(*args, **kwargs):
        started.set()
        release.wait(5)
        return original(*args, **kwargs)

    flat._take_image = blocking_take_image
    worker = threading.Thread(
        target=lambda: flat.get_flats("CLEAR", n_flats=1), daemon=True
    )
    worker.start()
    assert started.wait(5)

    with pytest.raises(SkyFlatRunningException):
        flat.get_flats("CLEAR", n_flats=1)

    release.set()
    worker.join(timeout=10)


def test_the_scope_is_left_untracked_at_the_end(tmp_path, coefficients_file):
    flat, fakes = build(tmp_path, coefficients_file)

    flat.get_flats("CLEAR", n_flats=2)

    assert not fakes["telescope"].tracking


def test_the_wheel_is_not_moved_when_it_is_already_in_place(
    tmp_path, coefficients_file
):
    """A redundant set_filter would also cost a focus-offset move."""
    flat, fakes = build(tmp_path, coefficients_file)

    flat.get_flats("CLEAR", n_flats=2)

    assert fakes["wheel"].moves == []


def test_a_failed_slew_is_fatal(tmp_path, coefficients_file):
    """Flats from wherever the telescope happened to be are not flats."""
    flat, fakes = build(tmp_path, coefficients_file, flat_position_max=0)

    def broken_slew(alt, az):
        raise OSError("mount not responding")

    fakes["telescope"].slew_to_alt_az = broken_slew

    with pytest.raises(Exception, match="flat position"):
        flat.get_flats("CLEAR", n_flats=1)


def test_the_scope_is_not_re_slewed_within_flat_position_max(
    tmp_path, coefficients_file
):
    flat, fakes = build(tmp_path, coefficients_file, flat_position_max=1)
    fakes["telescope"].alt = flat["flat_alt"]
    fakes["telescope"].az = (fakes["site"].azimuth + 180.0) % 360.0

    flat.get_flats("CLEAR", n_flats=2)

    assert fakes["telescope"].slews == 0


def test_the_flat_position_check_is_a_great_circle_distance(
    tmp_path, coefficients_file
):
    """Position.angsep() reads alt/az as (ra, dec): two points 2 deg apart at
    the zenith come out 180 deg apart, and every frame would re-slew."""
    flat, fakes = build(tmp_path, coefficients_file, flat_alt=89, flat_position_max=3)
    telescope = fakes["telescope"]

    telescope.alt, telescope.az = 89, 180  # 2 degrees away over the pole
    assert flat._at_flat_position(telescope, 89, 0)

    telescope.alt, telescope.az = 85, 180  # 6 degrees away
    assert not flat._at_flat_position(telescope, 89, 0)
