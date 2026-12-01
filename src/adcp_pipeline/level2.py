"""Level 2: masking, optional time averaging and smoothing, derived variables."""
import logging

import numpy as np

from .backscatter import backscatter

log = logging.getLogger(__name__)


def moving_average(array, depth_bins, time_steps, min_valid):
    """Centred moving average on (depth, time). Values that are NaN on input stay NaN."""
    if depth_bins % 2 == 0 or time_steps % 2 == 0:
        raise ValueError("Smoothing window sizes must be odd.")
    half_z, half_t = depth_bins // 2, time_steps // 2
    out = np.full(array.shape, np.nan, dtype=array.dtype)
    for i, j in zip(*np.where(np.isfinite(array))):
        window = array[max(i - half_z, 0):i + half_z + 1, max(j - half_t, 0):j + half_t + 1]
        valid = window[np.isfinite(window)]
        if valid.size >= min_valid:
            out[i, j] = valid.mean()
    return out


def time_average(data, seconds, min_valid_fraction, samples_per_period=None):
    """Average over consecutive periods; NaN where too few values are valid.

    The valid fraction is counted against samples_per_period (the burst length) if given,
    so that incomplete bursts do not pass; otherwise against the samples present.
    Angles are averaged as directions. 'time' becomes the mean time of the samples present.
    """
    period = np.floor((data["time"] - data["time"][0]) / seconds).astype(int)
    starts = np.flatnonzero(np.r_[True, np.diff(period) != 0])
    count = np.diff(np.r_[starts, len(period)])
    expected = np.maximum(count, samples_per_period or 0)

    def mean(values, required=expected):
        valid = np.isfinite(values)
        total = np.add.reduceat(np.where(valid, values, 0).astype(float), starts, axis=-1)
        n = np.add.reduceat(valid.astype(np.int32), starts, axis=-1)
        enough = (n > 0) & (n >= min_valid_fraction * required)
        return np.where(enough, total / np.maximum(n, 1), np.nan)

    out = {}
    for name, values in data.items():
        if name in ("depth", "zrange"):
            out[name] = values
        elif name == "time":
            out[name] = mean(values, required=0)  # every period keeps its time
        elif name in ("heading", "pitch", "roll"):
            angle = np.radians(values)
            out[name] = np.degrees(np.arctan2(mean(np.sin(angle)), mean(np.cos(angle))))
            if name == "heading":
                out[name] %= 360
        else:
            out[name] = mean(values)
    return out


def make_level2(level1, meta, config):
    """Return (data, noise_floor). The Level 1 arrays are not modified."""
    data = {k: v for k, v in level1.items() if not k.endswith("_qual")}
    for key, flags in level1.items():
        if key.endswith("_qual"):
            name = key[:-5]
            data[name] = np.where(flags > 0, np.nan, data[name]).astype(np.float32)

    if config.get("average_seconds"):
        data = time_average(data, config["average_seconds"], config.get("min_valid_fraction", 0.5),
                            meta.get("samples_per_burst"))

    # depth average from masked, unsmoothed velocities
    mean = {}
    for name in ["u", "v"]:
        count = np.isfinite(data[name]).sum(axis=0)
        total = np.nansum(data[name], axis=0)
        mean[name] = np.where(count > 0, total / np.maximum(count, 1), np.nan)
    data["mU"] = np.hypot(mean["u"], mean["v"])
    data["mdir"] = np.degrees(np.arctan2(mean["v"], mean["u"])) % 360

    if config.get("smoothing"):
        for name in ["u", "v", "w"]:
            data[name] = moving_average(data[name], **config["smoothing"])
    data["vel_mag"] = np.hypot(data["u"], data["v"])
    data["Sv"], noise = backscatter(data, meta, config)
    return data, noise
