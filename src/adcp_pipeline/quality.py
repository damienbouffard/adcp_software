"""Quality flags. Each test adds one bit, as in the LéXPLORE pipeline.

A test is skipped when its threshold is missing or null, or the instrument lacks the quantity.
"""
import logging

import numpy as np

log = logging.getLogger(__name__)

RANGE, INTERFACE, CORRELATION, PG14, PG3, ERROR_VELOCITY, TILT, CORRELATION_STD, ECHO_STEP = (2 ** i for i in range(9))


def interface_mask(depth, meta, config):
    """Depth bins affected by sidelobe reflection from the surface or bottom, plus one bin."""
    spread = 1 - np.cos(np.radians(meta["beam_angle"]))
    zt = meta["transducer_depth"]
    if meta["orientation"] == "up":
        return depth < zt * spread + meta["cell_size"]
    bottom = config.get("bottom_depth_m")
    if bottom is None:
        log.warning("No bottom_depth_m for a down-looking instrument: bottom interference not flagged.")
        return np.zeros(depth.shape, dtype=bool)
    return depth > bottom - (bottom - zt) * spread - meta["cell_size"]


def _beams(data, prefix):
    return [data[prefix + str(i)] for i in range(1, 5) if prefix + str(i) in data]


def quality_flags(data, meta, config):
    """Return {variable_qual: int16 array} for velocities and echoes."""
    limits = config["quality"]
    shape = data["u"].shape
    common = np.zeros(shape, dtype=np.int16)

    def flag(bit, failed):
        common[np.broadcast_to(failed, shape)] |= bit

    interface = interface_mask(data["depth"], meta, config)[:, None]
    flag(INTERFACE, interface)

    corr, echo = _beams(data, "corr"), _beams(data, "echo")
    if limits.get("min_correlation") is not None:
        low = np.zeros(shape, dtype=bool)
        for beam in corr:
            low |= beam < limits["min_correlation"]
        flag(CORRELATION, low)
    if limits.get("max_correlation_std") is not None:
        flag(CORRELATION_STD, np.std(np.stack(corr), axis=0) > limits["max_correlation_std"])
    if limits.get("min_percent_good_1_4") is not None and "prcnt_gd1" in data:
        flag(PG14, data["prcnt_gd1"] + data["prcnt_gd4"] < limits["min_percent_good_1_4"])
    if limits.get("max_percent_good_3") is not None and "prcnt_gd3" in data:
        flag(PG3, data["prcnt_gd3"] > limits["max_percent_good_3"])
    if limits.get("max_error_velocity_ms") is not None and "eu" in data:
        flag(ERROR_VELOCITY, np.abs(data["eu"]) > limits["max_error_velocity_ms"])
    if limits.get("max_tilt_deg") is not None:
        tilt = (np.abs(data["pitch"]) > limits["max_tilt_deg"]) | (np.abs(data["roll"]) > limits["max_tilt_deg"])
        flag(TILT, tilt)
    if limits.get("max_echo_step_counts") is not None:
        step = np.zeros(shape, dtype=bool)
        for beam in echo:
            step[1:] |= np.diff(beam, axis=0) > limits["max_echo_step_counts"]
        flag(ECHO_STEP, step)

    flags = {}
    for name in ["u", "v", "w"]:
        outside = ~np.isfinite(data[name]) | (np.abs(data[name]) > limits["max_speed_ms"])
        flags[name + "_qual"] = common.copy()
        flags[name + "_qual"][outside] |= RANGE
    echo_flag = np.where(np.broadcast_to(interface, shape), INTERFACE, 0).astype(np.int16)
    for i in range(1, len(echo) + 1):
        flags["echo{}_qual".format(i)] = echo_flag
    return flags
