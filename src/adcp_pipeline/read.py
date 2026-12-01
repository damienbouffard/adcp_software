"""Read any instrument with DOLfYN into plain NumPy arrays with common names.

Output names: time, depth, zrange, u, v, w, eu, echo1..4, corr1..4 (0-1), prcnt_gd1..4,
temp, heading, pitch, roll, battery. Quantities an instrument does not provide are left out.
"""
import logging
from datetime import datetime, timezone

import numpy as np

log = logging.getLogger(__name__)


def deployment_slice(sensor_depth, tolerance):
    """Samples between the first and last time the instrument is at its deployment depth."""
    sensor_depth = np.asarray(sensor_depth, dtype=float)
    deep = sensor_depth[sensor_depth > 0.9 * np.nanpercentile(sensor_depth, 90)]
    if deep.size == 0:
        raise ValueError("Cannot find the deployment period from the depth sensor.")
    at_depth = np.where(np.abs(sensor_depth - np.median(deep)) <= tolerance)[0]
    return slice(at_depth[0], at_depth[-1] + 1)


def _select_profile(result, config):
    """Nortek files with burst and averaged data give two datasets: take the one asked for."""
    datasets = result if isinstance(result, (tuple, list)) else [result]
    suffix = config.get("profile_suffix", "")
    for ds in datasets:
        if "vel" + suffix in ds:
            return ds, suffix
    raise ValueError("No 'vel{}' in this file.".format(suffix))


def _sensor_depth(ds, suffix):
    """Instrument depth [m] against time from the file, or None if it has no usable sensor."""
    if "depth" in ds:  # RDI depth field
        depth = ds["depth"].values.astype(float)
        if np.median(depth) > 0.5:
            return depth
    if "pressure" + suffix in ds:
        pressure = ds["pressure" + suffix].values.astype(float)
        pressure[(pressure < 0) | (pressure > 1000)] = np.nan  # out-of-water garbage
        if np.nanpercentile(pressure, 90) > 0.5:
            return pressure * 1.0197  # dbar to m of fresh water
    return None


def _epoch_seconds(text):
    return datetime.fromisoformat(text).replace(tzinfo=timezone.utc).timestamp()


def _check_surface(amplitude, zrange, transducer_depth, cell_size, beam_angle):
    """Warn if the strongest far echo (the surface) disagrees with the transducer depth.

    The surface appears between depth * cos(beam angle) (vertical side lobe) and the depth
    (main beams).
    """
    if zrange[-1] < 1.02 * transducer_depth:
        return  # the profile does not reach the surface
    profile = np.median(amplitude, axis=(0, 2))
    far = zrange > 0.5 * transducer_depth
    peak = np.argmax(profile[far])
    if peak == 0:
        return  # echo only decays with range: no surface peak to compare with
    surface = zrange[far][peak]
    tolerance = max(2 * cell_size, 0.02 * transducer_depth)
    lowest = transducer_depth * np.cos(np.radians(beam_angle))
    if not lowest - tolerance <= surface <= transducer_depth + tolerance:
        log.warning("Surface echo at %.1f m range, but transducer depth is %.1f m: check the depth.",
                    surface, transducer_depth)


def read(path, config, nens=None):
    """Return (data, meta) for the deployed part of one file."""
    import dolfyn

    ds, suffix = _select_profile(dolfyn.read(str(path), nens=nens), config)
    make = ds.attrs["inst_make"]
    orientation = ds.attrs["orientation"]
    if orientation not in ("up", "down"):
        orientation = config.get("orientation")
    if orientation not in ("up", "down"):
        raise ValueError("Set 'orientation' in the configuration.")

    if ds.attrs["coord_sys"] != "earth":
        dolfyn.rotate2(ds, "earth", inplace=True)

    declination = config.get("magnetic_declination_deg")
    if declination is None:
        log.warning("No magnetic declination set: u and v are relative to the file's heading reference.")
    else:
        dolfyn.set_declination(ds, declination, inplace=True)

    time_name, range_name = "time" + suffix, "range" + suffix
    time = ds[time_name].values.astype("datetime64[ms]").astype("int64") / 1000.0

    sensor = _sensor_depth(ds, suffix)
    start, stop = 0, len(time)
    if sensor is not None:
        period = deployment_slice(sensor, config.get("deployment_depth_tolerance_m", 2.0))
        start, stop = period.start, period.stop
    if config.get("start"):
        start = max(start, int(np.searchsorted(time, _epoch_seconds(config["start"]))))
    if config.get("end"):
        stop = min(stop, int(np.searchsorted(time, _epoch_seconds(config["end"]), side="right")))
    if stop <= start:
        raise ValueError("No data left in the deployment period.")
    keep_t = slice(start, stop)

    transducer_depth = config.get("transducer_depth_m")
    if transducer_depth is None:
        if sensor is None:
            raise ValueError("No usable depth sensor: set 'transducer_depth_m' in the configuration.")
        transducer_depth = float(np.nanmedian(sensor[keep_t]))

    zrange = ds[range_name].values.astype(float)
    depth = transducer_depth + (-1 if orientation == "up" else 1) * zrange
    keep_z = depth > 0
    cell_size = float(ds.attrs.get("cell_size" + suffix, ds.attrs.get("cell_size")))

    def profile(name):
        """(beam or component, range, time) as float32, only the kept times."""
        return ds[name].values[..., keep_t].astype(np.float32)

    data = {"time": time[keep_t], "depth": depth[keep_z], "zrange": zrange[keep_z]}
    velocity = profile("vel" + suffix)
    data["u"], data["v"], data["w"] = (velocity[i, keep_z] for i in range(3))
    if make == "TRDI":
        data["eu"] = velocity[3, keep_z]

    amplitude = profile("amp" + suffix)
    if orientation == "up":
        _check_surface(amplitude, zrange, transducer_depth, cell_size, float(ds.attrs["beam_angle"]))
    correlation_scale = 255.0 if make == "TRDI" else 100.0  # counts or percent
    for beam in range(amplitude.shape[0]):
        data["echo{}".format(beam + 1)] = amplitude[beam, keep_z]
        data["corr{}".format(beam + 1)] = profile("corr" + suffix)[beam, keep_z] / np.float32(correlation_scale)
    if "prcnt_gd" in ds:
        good = profile("prcnt_gd")
        for beam in range(4):
            data["prcnt_gd{}".format(beam + 1)] = good[beam, keep_z]

    for name in ["temp", "heading", "pitch", "roll"]:
        # ds["roll"], not ds.roll: the latter is an xarray method
        data[name] = ds[name + suffix].values[keep_t].astype(float)

    meta = {
        "make": make,
        "model": ds.attrs.get("inst_model"),
        "orientation": orientation,
        "transducer_depth": float(transducer_depth),
        "beam_angle": float(ds.attrs["beam_angle"]),
        "cell_size": cell_size,
        "samples_per_burst": ds.attrs.get("duty_cycle_n_burst"),
        "blank_dist": float(ds.attrs.get("blank_dist" + suffix, ds.attrs.get("blank_dist", np.nan))),
        "xmit_length": float(ds.attrs.get("transmit_pulse_m", np.nan)),
        "beam_freq": float(ds.attrs.get("freq") or config.get("frequency_khz")),
        "bandwidth": ds.attrs.get("bandwidth", np.nan),
        # Over all bins: those beyond the surface (dropped above) are closest to pure noise
        "echo_min": float(amplitude.min()),
    }
    return data, meta
