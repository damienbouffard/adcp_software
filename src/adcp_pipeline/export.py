"""NetCDF export with the variable names used for the LéXPLORE ADCP data on Datalakes."""
from datetime import datetime, timezone
from pathlib import Path

import netCDF4
import numpy as np

DZT, T = ("depth", "time"), ("time",)
VARIABLES = {
    "time": (T, "seconds since 1970-01-01 00:00:00", "time"),
    "depth": (("depth",), "m", "nominal depth"),
    "u": (DZT, "m s-1", "eastern velocity"),
    "v": (DZT, "m s-1", "northern velocity"),
    "w": (DZT, "m s-1", "upward velocity"),
    "temp": (T, "degC", "temperature"),
    "eu": (DZT, "m s-1", "velocity error"),
    **{"echo%d" % i: (DZT, "-", "Beam %d echo" % i) for i in range(1, 5)},
    **{"corr%d" % i: (DZT, "-", "Beam %d correlation" % i) for i in range(1, 5)},
    **{"prcnt_gd%d" % i: (DZT, "%", "Percentage Good %d" % i) for i in range(1, 5)},
    "battery": (T, "-", "Battery level"),
    "heading": (T, "deg", "Heading"),
    "roll": (T, "deg", "Roll"),
    "pitch": (T, "deg", "Pitch"),
}
DERIVED = {
    "mU": (T, "m s-1", "modulus of depth-averaged velocity"),
    "mdir": (T, "deg", "direction (anticlockwise from east) of depth-averaged velocity"),
    "Sv": (DZT, "dB", "beam-averaged absolute backscatter"),
    "vel_mag": (DZT, "m/s", "velocity magnitude"),
}


def write_netcdf(folder, level, data, meta, config, noise_floor=None):
    """Write one file named <level>_ADCP_<start>.nc and return its path.

    Every file has the same variables; those an instrument does not provide are all NaN.
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    start = datetime.fromtimestamp(data["time"][0], tz=timezone.utc)
    path = folder / "{}_ADCP_{}.nc".format(level, start.strftime("%Y%m%d_%H%M%S"))

    variables = dict(VARIABLES)
    if level == "L2":
        variables.update(DERIVED)
    else:
        variables["time_qual"] = (T, "0 = nothing to report, 1 = more investigation", "time_qual")
        data = dict(data, time_qual=np.zeros(len(data["time"])))
        for key in data:
            if key.endswith("_qual") and key != "time_qual":
                variables[key] = (DZT, "0 = nothing to report, >0 = failed tests (bit flags)", key)

    attributes = dict(config["attributes"])
    attributes.update({
        "source": "ADCP", "Instrument": "ADCP", "conventions": "CF 1.7",
        "up": str(meta["orientation"] == "up"),
        "instrument_make": meta["make"], "instrument_model": str(meta["model"]),
        "transducer_depth": meta["transducer_depth"],
        "beam_angle": meta["beam_angle"], "blank_dist": meta["blank_dist"],
        "xmit_length": meta["xmit_length"], "beam_freq": meta["beam_freq"],
        # number for RDI as in the Datalakes files, text for Nortek ("NARROW")
        "bandwidth": meta["bandwidth"] if isinstance(meta["bandwidth"], str) else float(meta["bandwidth"]),
    })
    if config.get("backscatter"):
        attributes["cabled"] = str(config["backscatter"]["power"] == "mains")
    if config.get("backscatter") and meta["make"] == "TRDI" and level == "L2":
        fixed = config["backscatter"].get("alpha_db_per_m")
        attributes["sound_absorption"] = ("{} dB/m".format(fixed) if fixed is not None else
                                          "Francois and Garrison (1982), fresh water, transducer temperature")
    if config.get("bottom_depth_m") is not None:
        attributes["bottom_depth"] = config["bottom_depth_m"]
    if config.get("magnetic_declination_deg") is not None:
        attributes["magnetic_declination"] = config["magnetic_declination_deg"]
    if config.get("average_seconds") and level == "L2":
        attributes["average_seconds"] = config["average_seconds"]
        attributes["processing"] = (
            "Velocities and other time series are averages over {} s periods (one burst per period for "
            "burst sampling), after removal of flagged samples; periods with valid samples below {:.0%} "
            "of a full burst (or of the samples present, without bursts) are empty. For currents, not for turbulence: use the Level 1 data for that."
        ).format(config["average_seconds"], config.get("min_valid_fraction", 0.5))
    if noise_floor is None and config.get("backscatter"):  # Level 1
        noise_floor = config["backscatter"].get("noise_floor_counts") or meta.get("echo_min")
    if noise_floor is not None and np.isfinite(noise_floor):
        attributes["Er"] = noise_floor

    with netCDF4.Dataset(path, "w", format="NETCDF4") as nc:
        nc.setncatts(attributes)
        nc.createDimension("time", None)
        nc.createDimension("depth", len(data["depth"]))
        for name, (dims, unit, long_name) in variables.items():
            var = nc.createVariable(name, np.float64, dims, fill_value=np.nan, zlib=True)
            var.units = unit
            var.long_name = long_name
            if name in data:  # otherwise the instrument has no such quantity: left empty
                var[:] = data[name]
    return path
