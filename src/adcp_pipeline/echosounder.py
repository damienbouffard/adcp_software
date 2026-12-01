"""Nortek Signature echosounder data: echo intensity against depth and time.

Usage: python -m adcp_pipeline.echosounder CONFIG.json [--data data] [--out FOLDER] [--nens N]

The configuration needs "input", "file_pattern", "name", "orientation", "transducer_depth_m"
(or a pressure sensor) and optionally "average_seconds". Writes Level1 (every ping) and, with
average_seconds, Level2 (averages). The echo is the intensity given by DOLfYN, not calibrated Sv.
"""
import argparse
import json
import logging
from datetime import datetime, timezone
from pathlib import Path

import netCDF4
import numpy as np

from .level2 import time_average
from .read import _sensor_depth, deployment_slice

log = logging.getLogger(__name__)


def read_echo(path, config, nens=None):
    import dolfyn

    result = dolfyn.read(str(path), nens=nens)
    datasets = result if isinstance(result, (tuple, list)) else [result]
    ds = next((d for d in datasets if "echo" in d), None)
    if ds is None:
        raise ValueError("No echosounder data in this file.")
    time = ds["time_echo"].values.astype("datetime64[ms]").astype("int64") / 1000.0

    # Pressure and temperature are recorded with the current profiles, not with the pings
    source = next(d for d in datasets if "temp" in d or "temp_avg" in d)
    suffix = "" if "temp" in source else "_avg"
    other = source["time" + suffix].values.astype("datetime64[ms]").astype("int64") / 1000.0
    temp = np.interp(time, other, source["temp" + suffix].values.astype(float))

    transducer_depth = config.get("transducer_depth_m")
    if transducer_depth is None:
        sensor = _sensor_depth(source, suffix)
        if sensor is None:
            raise ValueError("No usable depth sensor: set 'transducer_depth_m' in the configuration.")
        transducer_depth = float(np.nanmedian(sensor[deployment_slice(sensor, 2.0)]))

    zrange = ds["range_echo"].values.astype(float)
    depth = transducer_depth + (-1 if config["orientation"] == "up" else 1) * zrange
    keep = depth > 0
    data = {"time": time, "depth": depth[keep], "temp": temp,
            "echo": ds["echo"].values[keep].astype(np.float32)}
    return data, {"transducer_depth": transducer_depth, "echo_units": ds["echo"].attrs.get("units", "-")}


def write(folder, level, data, meta, config):
    folder.mkdir(parents=True, exist_ok=True)
    start = datetime.fromtimestamp(data["time"][0], tz=timezone.utc)
    path = folder / "{}_ECHO_{}.nc".format(level, start.strftime("%Y%m%d_%H%M%S"))
    with netCDF4.Dataset(path, "w", format="NETCDF4") as nc:
        nc.setncatts(dict(config.get("attributes", {}), transducer_depth=meta["transducer_depth"],
                          up=str(config["orientation"] == "up")))
        if level == "L2":
            nc.average_seconds = config["average_seconds"]
        nc.createDimension("time", None)
        nc.createDimension("depth", len(data["depth"]))
        for name, dims, unit, long_name in [
                ("time", ("time",), "seconds since 1970-01-01 00:00:00", "time"),
                ("depth", ("depth",), "m", "nominal depth"),
                ("temp", ("time",), "degC", "temperature"),
                ("echo", ("depth", "time"), meta["echo_units"], "echosounder intensity (uncalibrated)")]:
            var = nc.createVariable(name, np.float64 if name == "time" else np.float32, dims,
                                    fill_value=np.nan, zlib=True)
            var.units, var.long_name = unit, long_name
            var[:] = data[name]
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(prog="adcp_pipeline.echosounder", description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path)
    parser.add_argument("--nens", type=int)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    config = json.loads(args.config.read_text(encoding="utf-8"))
    out = (args.out or args.data)
    for path in sorted((args.data / "Level0" / config["input"]).glob(config["file_pattern"])):
        data, meta = read_echo(path, config, args.nens)
        logging.info("Wrote %s", write(out / "Level1" / config["name"], "L1", data, meta, config))
        if config.get("average_seconds"):
            # average the intensity in linear units, assuming it is given in dB
            linear = dict(data, echo=10 ** (data["echo"] / 10))
            mean = time_average(linear, config["average_seconds"], 0.5)
            mean["echo"] = (10 * np.log10(mean["echo"])).astype(np.float32)
            logging.info("Wrote %s", write(out / "Level2" / config["name"], "L2", mean, meta, config))


if __name__ == "__main__":
    main()
