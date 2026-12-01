"""Process the raw files of one or several deployments.

Usage: python -m adcp_pipeline CONFIG.json [CONFIG.json ...] [--data data]
"""
import argparse
import json
import logging
from pathlib import Path

from .events import apply_events
from .export import write_netcdf
from .level2 import make_level2
from .quality import quality_flags
from .read import read


def process_file(path, config, data_dir, nens=None):
    data, meta = read(path, config, nens)
    data.update(quality_flags(data, meta, config))
    if config.get("events"):
        apply_events(data, config["events"])
    out1 = write_netcdf(data_dir / "Level1" / config["name"], "L1", data, meta, config)
    level2, noise = make_level2(data, meta, config)
    out2 = write_netcdf(data_dir / "Level2" / config["name"], "L2", level2, meta, config, noise)
    return out1, out2


def main(argv=None):
    parser = argparse.ArgumentParser(prog="adcp_pipeline", description=__doc__)
    parser.add_argument("config", type=Path, nargs="+")
    parser.add_argument("--data", type=Path, default=Path("data"), help="folder containing Level0")
    parser.add_argument("--out", type=Path, help="folder for Level1 and Level2 (default: the data folder)")
    parser.add_argument("--nens", type=int, help="read only the first NENS ensembles, for testing")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    failed = []
    for config_path in args.config:
        config = json.loads(config_path.read_text(encoding="utf-8"))
        if config.get("events"):  # given relative to the configuration file
            config["events"] = (config_path.parent / config["events"]).resolve()
        logging.info("=== %s", config["name"])
        folder = args.data / "Level0" / config["input"]
        files = sorted(folder.glob(config["file_pattern"]))
        if not files:
            logging.error("No %s files in %s", config["file_pattern"], folder)
            failed.append(config["name"])
        for path in files:
            try:
                for out in process_file(path, config, args.out or args.data, args.nens):
                    logging.info("Wrote %s", out)
            except Exception as error:  # report and carry on with the other files
                logging.error("%s: %s: %s", path.name, type(error).__name__, error)
                failed.append(config["name"])
    if failed:
        raise SystemExit("Not processed: {}".format(", ".join(sorted(set(failed)))))


if __name__ == "__main__":
    main()
