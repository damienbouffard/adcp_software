"""Overview figures of the Level 2 files, for a check by eye.

Usage: python -m adcp_pipeline.plots [--data data] [--out figures]
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import netCDF4  # noqa: E402
import numpy as np  # noqa: E402

MAX_COLUMNS = 1500


def load(nc, name):
    return np.ma.filled(nc[name][:], np.nan)


def plot_file(path, out):
    with netCDF4.Dataset(path) as nc:
        time, depth = load(nc, "time"), load(nc, "depth")
        names = [n for n in ["u", "v", "w", "Sv", "echo1"] if np.isfinite(load(nc, n)).any()]
        if "Sv" in names and "echo1" in names:
            names.remove("echo1")
        if not any(n in names for n in "uvw"):
            names = ["u", "v", "w"] + names  # show that there is nothing
        step = max(1, len(time) // MAX_COLUMNS)
        t = (time[::step] / 86400.0)  # matplotlib dates: days since 1970-01-01
        fields = {n: load(nc, n)[:, ::step] for n in names}
        title = "{}  |  {}  |  transducer {:.1f} m".format(path.parent.name, path.name, float(nc.transducer_depth))

    fig, axes = plt.subplots(len(names), 1, figsize=(11, 2.4 * len(names)), sharex=True,
                             constrained_layout=True, squeeze=False)
    for ax, name in zip(axes[:, 0], names):
        values = fields[name]
        finite = values[np.isfinite(values)]
        if name in "uvw":
            limit = np.percentile(np.abs(finite), 98) if finite.size else 1
            kwargs = {"cmap": "RdBu_r", "vmin": -limit, "vmax": limit}
            label = name + " [m/s]"
        else:
            low, high = np.percentile(finite, [2, 98])
            kwargs = {"cmap": "viridis", "vmin": low, "vmax": high}
            label = "Sv [dB]" if name == "Sv" else "echo beam 1"
        mesh = ax.pcolormesh(t, depth, np.ma.masked_invalid(values), shading="nearest", **kwargs)
        ax.set_ylabel("depth [m]")
        ax.set_ylim(np.max(depth), np.min(depth))
        ax.set_facecolor("0.85")  # no valid data
        fig.colorbar(mesh, ax=ax, label=label, pad=0.01)
    axes[0, 0].set_title(title, fontsize=10)
    axes[-1, 0].xaxis.set_major_formatter(mdates.ConciseDateFormatter(mdates.AutoDateLocator()))
    axes[-1, 0].set_xlabel("time (UTC), grey: no valid data")
    out.mkdir(parents=True, exist_ok=True)
    target = out / "{}_{}.png".format(path.parent.name, path.stem)
    fig.savefig(target, dpi=110)
    plt.close(fig)
    return target


def main(argv=None):
    parser = argparse.ArgumentParser(prog="adcp_pipeline.plots", description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path, default=Path("figures"))
    args = parser.parse_args(argv)
    for path in sorted((args.data / "Level2").glob("*/L2_ADCP_*.nc")):
        print(plot_file(path, args.out))


if __name__ == "__main__":
    main()
