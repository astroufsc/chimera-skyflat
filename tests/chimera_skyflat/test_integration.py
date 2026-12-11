# SPDX-FileCopyrightText: 2015-present Antonio Kanaan <kanaan@astro.ufsc.br>
# SPDX-License-Identifier: GPL-2.0-or-later

"""The controller inside a Manager, over the bus, against the real Site and
the core's fake instruments: catches the API drift and the payloads msgspec
cannot encode, which mocked tests miss.
"""

import json
import random
import threading
import time

import pytest
from chimera.controllers.imageserver.imageserver import ImageServer
from chimera.controllers.scheduler.handlers import AutoFlatHandler
from chimera.controllers.scheduler.model import AutoFlat
from chimera.core.bus import Bus
from chimera.core.exceptions import ProgramExecutionException
from chimera.core.manager import Manager
from chimera.core.site import Site
from chimera.instruments.fakecamera import FakeCamera
from chimera.instruments.fakefilterwheel import FakeFilterWheel
from chimera.instruments.faketelescope import FakeTelescope

from chimera_skyflat.controllers.autoskyflat import AutoSkyFlat

# bright at any sun altitude, so exposures stay short: the bias term dominates
FLOOD_LIT_SKY = {"R": [1.0, 1.0, 100000.0], "B": [0.5, 1.0, 100000.0]}


@pytest.fixture
def manager():
    bus = Bus(f"tcp://127.0.0.1:{random.randint(20000, 60000)}")
    bus_thread = threading.Thread(
        target=bus.run_forever, name="test-manager-bus", daemon=True
    )
    bus_thread.start()
    assert bus._bus_started.wait(5)

    # as chimera.cli builds it; the fake telescope needs get_site() for alt/az
    site = Site()
    site["name"] = "test"
    manager = Manager(bus, site=site)
    yield manager

    manager.shutdown()
    bus.shutdown()
    bus_thread.join(timeout=10)


@pytest.fixture
def coefficients(tmp_path):
    return tmp_path / "coefficients.json"


@pytest.fixture
def skyflat(manager, tmp_path, coefficients):
    coefficients.write_text(json.dumps(FLOOD_LIT_SKY))

    manager.add_class(
        ImageServer, "test", {"images_dir": str(tmp_path), "httpd": False}
    )
    manager.add_class(FakeTelescope, "fake")
    manager.add_class(
        FakeCamera, "fake", {"ccd_width": 64, "ccd_height": 64, "use_dss": False}
    )
    manager.add_class(FakeFilterWheel, "fake", {"filters": ["R", "B"]})
    manager.add_class(
        AutoSkyFlat,
        "flats",
        {
            "site": "/Site/test",
            "telescope": "/FakeTelescope/fake",
            "camera": "/FakeCamera/fake",
            "filterwheel": "/FakeFilterWheel/fake",
            "dome": None,
            "coefficients_file": str(coefficients),
            # every sun altitude is in the window: no wall-clock dependence
            "sun_alt_hi": 90,
            "sun_alt_low": -90,
            "ideal_counts": 1000,
            "exptime_min": 0.0,
            "exptime_increment": 0.1,
            "flat_position_max": 0,
        },
    )

    return manager.get_proxy("/AutoSkyFlat/flats")


def test_a_flat_set_runs_over_the_bus(skyflat):
    frames = []

    def expose_complete(filter_id, i_flat, exp_time, sky_level):
        frames.append((filter_id, i_flat, exp_time, sky_level))

    skyflat.expose_complete += expose_complete
    try:
        taken = skyflat.get_flats("R", n_flats=2, request={"binning": "1x1"})

        assert taken == 2
        # msgspec silently drops an event with a numpy float in its payload
        deadline = time.time() + 10
        while len(frames) < 2 and time.time() < deadline:
            time.sleep(0.05)
        assert len(frames) == 2, f"expose_complete never arrived: {frames}"
        assert [f[0] for f in frames] == ["R", "R"]
        assert [f[1] for f in frames] == [1, 2]
        assert all(isinstance(f[3], float) for f in frames)
    finally:
        skyflat.expose_complete -= expose_complete


def test_abort_stops_a_running_set(skyflat):
    skyflat["exptime_max"] = 300
    done = threading.Event()
    taken = []

    def run():
        taken.append(skyflat.get_flats("R", n_flats=1000))
        done.set()

    worker = threading.Thread(target=run, daemon=True)
    worker.start()
    time.sleep(0.5)
    skyflat.abort()

    assert done.wait(30), "the set did not stop after abort()"


def test_abort_mid_exposure_returns_to_the_scheduler(
    manager, skyflat, coefficients, monkeypatch
):
    # a flat 1000 counts/s sky: every frame is 3 s, so the abort lands in expose()
    coefficients.write_text(json.dumps({"R": [0.0, 0.0, 1000.0]}))
    skyflat["ideal_counts"] = 3000
    monkeypatch.setattr(AutoFlatHandler, "autoflat", skyflat, raising=False)
    action = AutoFlat(filter="R", frames=50)
    errors = []

    def run():
        try:
            AutoFlatHandler.process(action)
        except ProgramExecutionException as e:
            errors.append(e)

    worker = threading.Thread(target=run, daemon=True)
    worker.start()
    # past the slews: abort only once a frame is being exposed
    camera = manager.get_proxy("/FakeCamera/fake")
    deadline = time.monotonic() + 30
    while not camera.is_exposing():
        assert time.monotonic() < deadline, "no exposure started"
        time.sleep(0.05)
    time.sleep(0.5)
    t0 = time.monotonic()
    AutoFlatHandler.abort(action)
    worker.join(timeout=15)

    assert not worker.is_alive(), "the run did not stop after abort()"
    assert time.monotonic() - t0 < 5
    # the executor marks a raise ERROR and a return ABORTED
    assert errors == []
