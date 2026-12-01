"""Dissipation rate from along-beam velocities with the structure function method.

Wiles et al. (2006), Geophys. Res. Lett. 33, L21608. For each burst, beam and bin:
    D(r) = mean[(v'(x - r/2) - v'(x + r/2))^2]  =  N + A r^(2/3)
with v' the velocity minus its burst mean, r the along-beam separation, and
    epsilon = (A / C2)^(3/2),  C2 = 2.1
N is twice the noise variance. For high-resolution (pulse-coherent) burst data: Aquadopp HR and
Signature HR. Not meaningful for ensemble-averaged data.

Limits: velocity ambiguity is not unwrapped; shear that varies within the fit length and surface
waves add to D(r) and raise epsilon. Always check A > 0, the fit quality (r2) and N.

Usage: python -m adcp_pipeline.turbulence CONFIG.json [--data data] [--out FOLDER] [--nens N]
"""
import argparse
import json
import logging
from datetime import datetime, timezone
from pathlib import Path

import netCDF4
import numpy as np

from .read import _select_profile, _sensor_depth, deployment_slice

log = logging.getLogger(__name__)
C2 = 2.1


def structure_function_fit(velocity, spacing, r_max, min_pairs_fraction=0.5, min_separations=4):
    """Fit one burst of one beam.

    velocity : (bins, samples) along-beam velocity, NaN where rejected
    spacing : along-beam distance between bins [m]
    r_max : largest separation used [m]
    Returns (epsilon, A, N, r2), each (bins,). Centred differences are used, so bins closer
    than half a separation to either end use only the shorter separations.
    """
    bins, samples = velocity.shape
    count = np.isfinite(velocity).sum(axis=1)
    mean = np.where(count > 0, np.nansum(velocity, axis=1) / np.maximum(count, 1), np.nan)
    fluct = velocity - mean[:, None]

    lags = np.arange(1, int(round(r_max / spacing)) + 1)
    D = np.full((bins, len(lags)), np.nan)
    for k, lag in enumerate(lags):
        if lag >= bins:
            break
        diff = fluct[lag:] - fluct[:-lag]
        valid = np.isfinite(diff).sum(axis=1)
        value = np.where(valid >= min_pairs_fraction * samples,
                         np.nansum(diff ** 2, axis=1) / np.maximum(valid, 1), np.nan)
        # value[i] belongs to the pair (i, i + lag): assign it to the middle bin(s)
        low, high = lag // 2, (lag + 1) // 2
        for shift in {low, high}:
            part = np.full(bins, np.nan)
            part[shift:shift + len(value)] = value
            D[:, k] = part if shift == low else np.where(
                np.isfinite(D[:, k]) & np.isfinite(part), (D[:, k] + part) / 2, np.nan)

    x = (lags * spacing) ** (2.0 / 3.0)
    epsilon, A, N, r2 = (np.full(bins, np.nan) for _ in range(4))
    for i in range(bins):
        good = np.isfinite(D[i])
        if good.sum() < min_separations:
            continue
        slope, intercept = np.polyfit(x[good], D[i][good], 1)
        residual = D[i][good] - (slope * x[good] + intercept)
        total = np.sum((D[i][good] - D[i][good].mean()) ** 2)
        A[i], N[i] = slope, intercept
        r2[i] = 1 - np.sum(residual ** 2) / total if total > 0 else np.nan
        if slope > 0:
            epsilon[i] = (slope / C2) ** 1.5
    return epsilon, A, N, r2


def read_beams(path, config, nens=None):
    """Along-beam velocities of the slanted beams, one array (beam, bins, samples)."""
    import dolfyn

    ds, suffix = _select_profile(dolfyn.read(str(path), nens=nens), config)
    if ds.attrs["coord_sys"] != "beam":
        dolfyn.rotate2(ds, "beam", inplace=True)
    time = ds["time" + suffix].values.astype("datetime64[ms]").astype("int64") / 1000.0
    sensor = _sensor_depth(ds, suffix)
    keep = slice(0, len(time))
    if sensor is not None:
        keep = deployment_slice(sensor, config.get("deployment_depth_tolerance_m", 2.0))
    transducer_depth = config.get("transducer_depth_m")
    if transducer_depth is None:
        if sensor is None:
            raise ValueError("No usable depth sensor: set 'transducer_depth_m'.")
        transducer_depth = float(np.nanmedian(sensor[keep]))
    scale = 255.0 if ds.attrs["inst_make"] == "TRDI" else 100.0
    velocity = ds["vel" + suffix].values[..., keep].astype(np.float32)
    correlation = ds["corr" + suffix].values[..., keep] / np.float32(scale)
    velocity[correlation < config["quality"]["min_correlation"]] = np.nan
    zrange = ds["range" + suffix].values.astype(float)
    sign = -1 if ds.attrs["orientation"] == "up" else 1
    angle = np.radians(float(ds.attrs["beam_angle"]))
    cell = float(zrange[1] - zrange[0])
    return {"time": time[keep], "velocity": velocity, "depth": transducer_depth + sign * zrange,
            "spacing": cell / np.cos(angle)}


def burst_slices(time, burst_seconds):
    """Consecutive periods of burst_seconds counted from the first sample."""
    period = np.floor((time - time[0]) / burst_seconds).astype(int)
    starts = np.flatnonzero(np.r_[True, np.diff(period) != 0])
    return [slice(a, b) for a, b in zip(starts, np.r_[starts[1:], len(time)])]


def process(path, config, nens=None):
    settings = config["turbulence"]
    beams = read_beams(path, config, nens)
    velocity = beams["velocity"]
    slices = [s for s in burst_slices(beams["time"], settings["burst_period_s"])
              if s.stop - s.start >= settings["min_samples"]]
    shape = (velocity.shape[0], velocity.shape[1], len(slices))
    out = {name: np.full(shape, np.nan) for name in ["epsilon", "A", "N", "r2"]}
    for j, s in enumerate(slices):
        for b in range(shape[0]):
            fit = structure_function_fit(velocity[b][:, s], beams["spacing"], settings["r_max_m"])
            for name, value in zip(["epsilon", "A", "N", "r2"], fit):
                out[name][b, :, j] = value
    out["time"] = np.array([beams["time"][s].mean() for s in slices])
    out["depth"] = beams["depth"]
    return out


def write(folder, out, config):
    folder.mkdir(parents=True, exist_ok=True)
    start = datetime.fromtimestamp(out["time"][0], tz=timezone.utc)
    path = folder / "L2_TURB_{}.nc".format(start.strftime("%Y%m%d_%H%M%S"))
    with netCDF4.Dataset(path, "w", format="NETCDF4") as nc:
        nc.setncatts(config.get("attributes", {}))
        nc.method = "structure function (Wiles et al., 2006), C2 = {}".format(C2)
        nc.settings = json.dumps(config["turbulence"])
        nc.createDimension("time", None)
        nc.createDimension("depth", len(out["depth"]))
        nc.createDimension("beam", out["epsilon"].shape[0])
        for name, dims, unit, long_name in [
                ("time", ("time",), "seconds since 1970-01-01 00:00:00", "mean time of the burst"),
                ("depth", ("depth",), "m", "nominal depth"),
                ("epsilon", ("beam", "depth", "time"), "m2 s-3", "dissipation rate of turbulent kinetic energy"),
                ("A", ("beam", "depth", "time"), "m4/3 s-2", "fitted slope of D(r) against r^(2/3)"),
                ("N", ("beam", "depth", "time"), "m2 s-2", "fitted offset (twice the noise variance)"),
                ("r2", ("beam", "depth", "time"), "-", "coefficient of determination of the fit")]:
            var = nc.createVariable(name, np.float64, dims, fill_value=np.nan, zlib=True)
            var.units, var.long_name = unit, long_name
            var[:] = out[name]
    return path


def main(argv=None):
    parser = argparse.ArgumentParser(prog="adcp_pipeline.turbulence", description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path)
    parser.add_argument("--nens", type=int)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    config = json.loads(args.config.read_text(encoding="utf-8"))
    if "turbulence" not in config:
        raise SystemExit("The configuration has no 'turbulence' section.")
    for path in sorted((args.data / "Level0" / config["input"]).glob(config["file_pattern"])):
        out = process(path, config, args.nens)
        logging.info("Wrote %s", write((args.out or args.data) / "Level2" / config["name"], out, config))


if __name__ == "__main__":
    main()
