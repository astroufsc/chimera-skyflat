# SPDX-FileCopyrightText: 2015-present Antonio Kanaan <kanaan@astro.ufsc.br>
# SPDX-License-Identifier: GPL-2.0-or-later

import datetime as dt
import json
import os
import re
import threading
import time

import numpy as np
from astropy.io import fits
from chimera.controllers.imageserver.imagerequest import ImageRequest
from chimera.core.chimeraobject import ChimeraObject
from chimera.core.event import event
from chimera.core.exceptions import ChimeraException
from chimera.interfaces.camera import Shutter
from chimera.interfaces.telescope import TelescopePierSide
from chimera.util.coord import CoordUtil
from chimera.util.image import Image, ImageUtil

from chimera_skyflat.interfaces.autoskyflat import IAutoSkyFlat

__author__ = "kanaan"

# seconds between the two sun samples the rate comes from; sampling every
# integration step would cost a bus call per 0.2 s for ~1% in counts
SUN_TRACK_BASELINE = 60.0

# sky-model gain limits; needing more means the coefficients file is wrong
MODEL_GAIN_MIN = 0.02
MODEL_GAIN_MAX = 50.0

# per-frame correction cap, so one cloud or bad readout cannot throw the set
MAX_FRAME_RATIO = 4.0

# within this fraction of ideal_counts the model counts as calibrated
CONVERGED_BAND = 0.25


class SkyFlatMaxExptimeReached(ChimeraException):
    """
    Raised when exposure time is longer than exptime_max. See config.
    """


class SkyFlatRunningException(ChimeraException):
    """
    Raised when get_flats is called while another run is in progress.
    """


class AutoSkyFlat(ChimeraObject, IAutoSkyFlat):
    def __init__(self):
        ChimeraObject.__init__(self)
        self._abort = threading.Event()
        self._abort.clear()
        # one set at a time: the scheduler can fork duplicate programs
        self._run_lock = threading.Lock()
        self.scale = self.slope = self.bias = None
        # coefficients file, cached for one run
        self._coefficients = None

    #
    # proxies
    #

    def _get_tel(self):
        return self.get_proxy(self["telescope"])

    def _get_cam(self):
        return self.get_proxy(self["camera"])

    def _get_filter_wheel(self):
        return self.get_proxy(self["filterwheel"])

    def _get_site(self):
        return self.get_proxy(self["site"])

    #
    # sun
    #

    def _sun_track(self):
        """(altitude [deg], rate [deg/s], dusk) from the site.

        Float accessors only: ``sunpos()`` returns a ``Position``, which the
        bus cannot encode.
        """
        site = self._get_site()
        now = site.ut()
        alt_now = float(site.sun_altitude(now))
        alt_later = float(
            site.sun_altitude(now + dt.timedelta(seconds=SUN_TRACK_BASELINE))
        )
        rate = (alt_later - alt_now) / SUN_TRACK_BASELINE
        # follows the sun, not the wall clock, so it holds under time_speedup
        return alt_now, rate, bool(site.is_dusk())

    #
    # instrument helpers
    #

    def _set_filter(self, filter_id):
        """Move the wheel unless it is already on ``filter_id``.

        ImageRequest has no filter key, so the controller drives the wheel.
        A redundant set_filter also costs a focus-offset move.
        """
        if self["filterwheel"] is None:
            return
        fw = self._get_filter_wheel()
        try:
            if fw.get_filter() == filter_id:
                return
        except Exception:
            self.log.debug("Could not read the current filter, setting it anyway.")
        fw.set_filter(filter_id)

    def _take_image(self, exptime, filter_id, request=None):
        cam = self._get_cam()
        self._set_filter(filter_id)

        imrequest = ImageRequest(
            # plain float: msgspec cannot encode a numpy scalar
            exptime=float(exptime),
            frames=1,
            shutter=Shutter.OPEN,
            filename=os.path.basename(ImageUtil.make_filename("skyflat-$DATE-$TIME")),
            type="sky-flat",
            compress_format=self["compress_format"],
        )
        if request is not None:
            imrequest.update(request)

        self.log.debug(f"Starting frame. ImageRequest: {imrequest}")
        frames = cam.expose(imrequest)
        self.log.debug("End frame")

        if self._abort.is_set():
            # return, not raise: the scheduler marks a raise ERROR, a return ABORTED
            self.log.warning("Aborting exposure!")
            return None, None

        if not frames:
            raise ChimeraException("Could not take an image")

        image = Image.from_url(frames[0])
        if image is None:
            raise ChimeraException(f"Could not open the image at {frames[0]}")

        if not os.path.exists(image.filename):
            # remote image server: fetch the pixels to measure the sky
            t0 = time.time()
            self.log.debug(f"Downloading image from server to {image.filename}")
            if not ImageUtil.download(image):
                raise ChimeraException(
                    f"Error downloading image {image.filename} from {image.http()}"
                )
            self.log.debug(f"Finished download. Took {time.time() - t0:3.2f} seconds")

        return image.filename, image

    def _move_scope(self, tracking=False):
        """Point at the anti-solar flat position. A failed slew is fatal."""
        tel = self._get_tel()
        # smallest twilight gradient (arXiv:1407.8283); moves with the sun
        flat_alt = float(self["flat_alt"])
        flat_az = (float(self._get_site().sun_azimuth()) + 180.0) % 360.0

        if self["pier_side"] is not None and tel.features("TelescopePier"):
            try:
                side = self["pier_side"]
                if isinstance(side, str):
                    side = TelescopePierSide(side.upper())
                self.log.debug(f"Setting telescope pier side to {side}.")
                tel.set_pier_side(side)
            except Exception:
                self.log.exception("Could not set the pier side, going on without it.")

        if self._at_flat_position(tel, flat_alt, flat_az):
            self.log.debug(
                f"Telescope is within {self['flat_position_max']} degrees of the "
                f"flat position. Not moving."
            )
        else:
            self.log.debug(f"Slewing scope to alt {flat_alt:.2f} az {flat_az:.2f}.")
            try:
                tel.slew_to_alt_az(flat_alt, flat_az)
            except Exception as e:
                raise ChimeraException(
                    f"Could not slew to the flat position "
                    f"(alt {flat_alt:.2f} az {flat_az:.2f}): {e}"
                ) from e

        if tracking:
            self._start_tracking()
        else:
            self._stop_tracking()

    def _at_flat_position(self, tel, flat_alt, flat_az):
        """True when within flat_position_max of the target.

        The target follows the sun, so this also sets how often the set
        re-points.
        """
        if not self["flat_position_max"]:
            return False
        try:
            alt, az = tel.get_position_alt_az()
            # gcdist: Position.angsep reads the pair as (ra, dec)
            separation = np.degrees(
                CoordUtil.gcdist(
                    (np.radians(float(az)), np.radians(float(alt))),
                    (np.radians(flat_az), np.radians(flat_alt)),
                )
            )
            return separation < float(self["flat_position_max"])
        except Exception:
            self.log.debug("Could not read the telescope position, slewing anyway.")
            return False

    def _stop_tracking(self):
        try:
            self.log.debug("Skyflat is stopping telescope tracking")
            self._get_tel().stop_tracking()
        except Exception:
            self.log.exception("Error stopping telescope tracking")

    def _start_tracking(self, wait=True, timeout=30.0):
        try:
            self.log.debug("Skyflat is starting telescope tracking")
            tel = self._get_tel()
            tel.start_tracking()
            if not wait:
                return
            # bounded and abortable
            deadline = time.time() + timeout
            while time.time() < deadline:
                if tel.is_tracking():
                    return
                if self._abort.wait(0.5):
                    return
            self.log.warning(f"Telescope did not report tracking within {timeout} s.")
        except Exception:
            self.log.exception("Error starting telescope tracking")

    #
    # sky model
    #

    def _read_coefficients(self):
        """The coefficients file, cached for one run; a refit applies next run."""
        if self._coefficients is None:
            self._coefficients = self.read_coefficients_file(self["coefficients_file"])
        return self._coefficients

    def _load_coefficients(self, filter_id):
        """Point the sky model at ``filter_id``'s scale/slope/bias."""
        coefficients = self._read_coefficients()
        if filter_id not in coefficients:
            raise ChimeraException(
                f"No sky brightness coefficients for filter {filter_id} in "
                f"{self['coefficients_file']} (have: "
                f"{', '.join(sorted(coefficients))})"
            )
        self.scale, self.slope, self.bias = (
            float(value) for value in coefficients[filter_id][:3]
        )
        return self.scale, self.slope, self.bias

    def _sky_rate(self, sun_alt_degrees, model_gain=1.0):
        """Modelled sky rate (counts/s) at a sun altitude in degrees.

        The fit is in radians. ``model_gain`` scales the whole rate, bias
        included: the zero point belongs to the model, not to one term.
        """
        return (
            self.exp_arg(np.radians(sun_alt_degrees), self.scale, self.slope, self.bias)
            * model_gain
        )

    #
    # main entry point
    #

    def get_flats(self, filter_id, n_flats=None, request=None):
        """
        Take flats on filter_id filter.

        * 1 - Wait for the Sun to enter the altitude strip where we can take skyflats
        * 2 - Compute the exposure time from the sky brightness model
        * 3 - Take a flat and measure it
        * 4 - Correct the model with the measurement
        * 5 - Goto 2 until n_flats is reached or the Sun leaves the strip

        :param filter_id: Filter name to take the Flats
        :param n_flats: Number of flats to take. None for maximum on the sun interval.
        :param request: Additional keywords to pass to ImageRequest.
        :return: Number of flats taken.
        """
        if not self._run_lock.acquire(blocking=False):
            raise SkyFlatRunningException(
                "A sky flat run is already in progress on this controller."
            )
        try:
            self._abort.clear()
            return self._get_flats(filter_id, n_flats, request)
        finally:
            self._run_lock.release()

    def _get_flats(self, filter_id, n_flats, request):
        self._coefficients = None  # a run always starts from a fresh read
        self._load_coefficients(filter_id)
        self.log.debug(
            f"Skyflat parameters: n_flats = {n_flats}, filter = {filter_id}, "
            f"scale = {self.scale}, slope = {self.slope}, bias = {self.bias}"
        )

        # wheel first: it is the slowest move before the first frame
        self._set_filter(filter_id)
        self._move_scope(tracking=False)

        if not self._wait_for_sun_window():
            return 0

        i_flat = 0
        model_gain = 1.0
        last_exptime = None
        calibrated = False
        tried_filters = {filter_id}

        while True:
            sun_alt, sun_rate, dusk = self._sun_track()
            if not self["sun_alt_low"] < sun_alt < self["sun_alt_hi"]:
                self.log.info(
                    f"Sun altitude {sun_alt:.2f} left the flat window "
                    f"[{self['sun_alt_low']}, {self['sun_alt_hi']}]. "
                    f"Done {i_flat} flats on filter {filter_id}."
                )
                break

            if i_flat == n_flats:
                self.log.debug(f"Done {i_flat} flats on filter {filter_id}")
                break

            if self._abort.is_set():
                self.log.warning("Aborting!")
                break

            computed = self.compute_sky_flat_time(model_gain)

            if computed is False:
                # too dim within exptime_max: step to a more sensitive filter
                next_filter = self._next_filter(filter_id, tried_filters, True, sun_alt)
                if next_filter is None:
                    break
                self.log.info(
                    f"{filter_id} needs more than {self['exptime_max']} s; "
                    f"switching to {next_filter}."
                )
                filter_id = next_filter
                tried_filters.add(next_filter)
                self._load_coefficients(filter_id)
                self._set_filter(filter_id)
                model_gain, last_exptime, calibrated = 1.0, None, False
                continue

            exptime, expected_counts = computed

            if exptime < float(self["exptime_min"]):
                # sky too bright for this filter
                if dusk:
                    self.log.debug("Exposure time too low. Waiting 5 seconds.")
                    if self._abort.wait(5):
                        break
                    continue
                # dawn only brightens: step to a less sensitive filter
                next_filter = self._next_filter(
                    filter_id, tried_filters, False, sun_alt
                )
                if next_filter is None:
                    self.log.info(
                        "Exposure time too low and no less sensitive filter "
                        "left. Finishing this filter..."
                    )
                    break
                self.log.info(
                    f"{filter_id} saturates in under {self['exptime_min']} s; "
                    f"switching to {next_filter}."
                )
                filter_id = next_filter
                tried_filters.add(next_filter)
                self._load_coefficients(filter_id)
                self._set_filter(filter_id)
                model_gain, last_exptime, calibrated = 1.0, None, False
                continue

            exptime, expected_counts = self._clamp_exptime(
                exptime, expected_counts, last_exptime
            )

            self.log.debug(
                f"Taking sky flat image with exptime = {exptime:.2f} s "
                f"(expecting {expected_counts:.0f} counts, gain {model_gain:.3f})"
            )
            self._move_scope(tracking=self["tracking"])
            filename, image = self._take_image(exptime, filter_id, request=request)
            if filename is None:
                break  # aborted during the exposure
            try:
                sky_level = self.get_sky_level(filename, image)
            finally:
                if image is not None:
                    image.close()
            last_exptime = exptime

            if self["max_counts"] and sky_level > self["max_counts"]:
                # saturated: not published or counted, but it still corrects
                # the model
                self.log.warning(
                    f"Sky flat measured {sky_level:.0f} counts, above "
                    f"max_counts = {self['max_counts']}: discarding the frame."
                )
            else:
                i_flat += 1
                self.expose_complete(filter_id, i_flat, exptime, sky_level)

            model_gain, calibrated = self._correct_model(
                model_gain, sky_level, expected_counts, calibrated=calibrated
            )
            self.log.debug(
                f"Done taking image, average counts = {sky_level:.1f} "
                f"(expected {expected_counts:.1f}). New model gain = {model_gain:.3f}"
            )

        self._stop_tracking()
        return i_flat

    def _wait_for_sun_window(self):
        """Wait for the sun to enter the strip; False if it is over or aborted."""
        while True:
            sun_alt, _, dusk = self._sun_track()
            if self["sun_alt_low"] < sun_alt < self["sun_alt_hi"]:
                return True

            # the window is over: below the strip at dusk, above it at dawn
            if dusk and sun_alt < self["sun_alt_low"]:
                self.log.info(
                    f"Finishing flats. Sun altitude {sun_alt:.2f} is below "
                    f"{self['sun_alt_low']}"
                )
                return False
            if not dusk and sun_alt > self["sun_alt_hi"]:
                self.log.info(
                    f"Finishing flats. Sun altitude {sun_alt:.2f} is above "
                    f"{self['sun_alt_hi']}"
                )
                return False

            if self._abort.is_set():
                self.log.warning("Aborting!")
                return False

            self.log.debug(
                f"Sun altitude is {sun_alt:.2f}, waiting for it to be between "
                f"{self['sun_alt_low']} and {self['sun_alt_hi']}"
            )
            if self._abort.wait(5):
                self.log.warning("Aborting!")
                return False

    def _clamp_exptime(self, exptime, expected_counts, last_exptime):
        """Limit the exposure change between frames to max_exptime_step.

        One bad measurement would otherwise put the next frame near full
        well. The expected counts are scaled with the clamp.
        """
        step = float(self["max_exptime_step"] or 0)
        if not last_exptime or step <= 1:
            return exptime, expected_counts

        clamped = min(max(exptime, last_exptime / step), last_exptime * step)
        if clamped == exptime:
            return exptime, expected_counts

        self.log.debug(
            f"Clamping exposure time {exptime:.2f} -> {clamped:.2f} s "
            f"(at most x{step} from the last frame)"
        )
        return clamped, expected_counts * clamped / exptime

    def _correct_model(self, model_gain, sky_level, expected_counts, calibrated=True):
        """Fold one measurement into the multiplicative model gain.

        The coefficients fix the sky's shape in sun altitude; what changes
        night to night is its normalisation, so the correction scales the
        gain. It is taken whole until a frame lands within CONVERGED_BAND,
        then damped by correction_damping.

        :return: ``(model_gain, calibrated)``
        """
        if expected_counts <= 0 or sky_level <= 0:
            return model_gain, calibrated

        ratio = float(
            np.clip(sky_level / expected_counts, 1 / MAX_FRAME_RATIO, MAX_FRAME_RATIO)
        )
        on_target = abs(ratio - 1) <= CONVERGED_BAND
        calibrated = calibrated or on_target

        damping = float(self["correction_damping"]) if calibrated else 1.0
        corrected = model_gain * ratio**damping
        return float(np.clip(corrected, MODEL_GAIN_MIN, MODEL_GAIN_MAX)), calibrated

    def compute_sky_flat_time(self, model_gain=1.0):
        """Exposure time that reaches ideal_counts, and the counts expected.

        :param model_gain: Multiplicative correction on the sky model, 1.0
            for the coefficients file as fitted.
        :return: ``(exposure_time, expected_counts)``, or False when the sky
            cannot deliver ideal_counts within exptime_max.

        Requires self.scale, self.slope and self.bias (see
        _load_coefficients).
        """
        increment = float(self["exptime_increment"])
        exptime_max = float(self["exptime_max"])
        ideal_counts = float(self["ideal_counts"])
        n_wait_iter = 0

        while True:
            sun_alt, sun_rate, dusk = self._sun_track()
            counts = 0.0
            exposure_time = 0.0

            while exposure_time <= exptime_max:
                # the sun moves during the exposure; float() for msgspec
                rate = float(
                    self._sky_rate(sun_alt + sun_rate * exposure_time, model_gain)
                )
                if counts + rate * increment >= ideal_counts:
                    # partial last step: whole increments are coarse on bright sky
                    exposure_time += (ideal_counts - counts) / rate
                    self.log.debug(
                        f"Exposure time {exposure_time:.2f} s reaches "
                        f"{ideal_counts:.0f} counts at sun altitude {sun_alt:.2f}"
                    )
                    return exposure_time, ideal_counts
                counts += rate * increment
                exposure_time += increment

            self.log.debug(
                f"Computed exposure: sun altitude {sun_alt:.2f}, counts {counts:.0f}"
            )
            if dusk:
                # dusk: it only gets worse from here
                self.log.warning(
                    f"Computed exposure time {exposure_time:.2f} exceeded the limit "
                    f"of {exptime_max}. Finishing this filter..."
                )
                return False
            # dawn: wait until the exposure fits or the window closes;
            # max_wait_iter backstops a stalled clock
            if sun_alt >= float(self["sun_alt_hi"]):
                self.log.warning(
                    f"Sun altitude {sun_alt:.2f} reached the top of the flat "
                    f"window before {exptime_max} s was enough. Giving up."
                )
                return False
            if n_wait_iter >= self["max_wait_iter"] and sun_rate <= 0:
                self.log.warning(
                    "Maximum number of wait iterations reached and the sun is "
                    "not rising. Giving up."
                )
                return False

            self.log.info(
                f"Computed exposure time {exposure_time:.2f} exceeded the limit of "
                f"{exptime_max}. Sun at {sun_alt:.2f}, rising - waiting 6 sec..."
            )
            n_wait_iter += 1
            if self._abort.wait(6):
                self.log.warning("Aborting!")
                return False

    def get_sky_level(self, filename, image):
        """
        Returns average counts from image
        """
        frame = fits.getdata(filename)
        # plain float: a numpy scalar silently drops the expose_complete event
        return float(np.mean(frame))

    def abort(self):
        """Stop the running set as soon as the current frame allows."""
        self._abort.set()
        try:
            self._get_cam().abort_exposure()
        except Exception:
            self.log.exception("Error aborting the current exposure")

    @event
    def expose_complete(self, filter_id, i_flat, exp_time, sky_level):
        """
        Called on exposure completion
        """

    def read_coefficients_file(self, filename):
        with open(os.path.expanduser(filename)) as f:
            coefficients = json.loads(re.sub("#(.*)", "", f.read()))
        return coefficients

    def _next_filter(self, filter_id, tried, need_brighter, sun_alt):
        """The next filter to try when this one cannot reach ideal_counts.

        Ranked by each filter's modelled rate at this sun altitude, not by
        scale (the rate at altitude 0): the filters cross as twilight fades.

        ``need_brighter`` follows the reason for switching, not the twilight:
        over exptime_max needs a more sensitive filter (True), under
        exptime_min a less sensitive one (False). None when nothing is left
        in that direction.
        """
        if not self["filter_fallback"]:
            return None
        coefficients = self._read_coefficients()
        if filter_id not in coefficients:
            return None

        def rate(values):
            scale, slope, bias = (float(value) for value in values[:3])
            return scale * np.exp(slope * np.radians(sun_alt)) + bias

        rates = {name: rate(values) for name, values in coefficients.items()}
        current = rates[filter_id]
        candidates = [
            (value, name)
            for name, value in rates.items()
            if name not in tried
            and (value > current if need_brighter else value < current)
        ]
        if not candidates:
            return None
        return min(candidates)[1] if need_brighter else max(candidates)[1]

    def exp_arg(self, x, scale, slope, bias):
        """Sky brightness model: counts/s at a sun altitude in RADIANS."""
        return scale * np.exp(slope * x) + bias
