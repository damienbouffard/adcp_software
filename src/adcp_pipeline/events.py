"""Manual event flags: periods known to be bad (maintenance, divers, obstacles...).

One table per instrument, semicolon separated, as in the LéXPLORE processing:
    start;stop;parameter;depth;comments
- start, stop: UTC, "YYYYMMDD HH:MM:SS", both included. An empty stop means "still ongoing".
- parameter: "All" or variable names, e.g. "u,v,w".
- depth: empty or "All"; a range "10-20"; or values "10,12.5" [m], matched to the nearest bin
  within half a bin.
Flagged values get bit 512 in <variable>_qual (Level 1) and are empty in Level 2.
Lines that cannot be understood are reported and skipped.
"""
import csv
import logging
from datetime import datetime, timezone

import numpy as np

log = logging.getLogger(__name__)

EVENT = 512
COLUMNS = ["start", "stop", "parameter", "depth", "comments"]


def _seconds(text):
    return datetime.strptime(text, "%Y%m%d %H:%M:%S").replace(tzinfo=timezone.utc).timestamp()


def _depth_mask(spec, depth):
    if spec.lower() in ("", "all"):
        return np.ones(depth.shape, dtype=bool)
    half_bin = (np.median(np.abs(np.diff(depth))) / 2 if len(depth) > 1 else 0) + 1e-6
    if "-" in spec:
        low, high = sorted(float(v) for v in spec.split("-"))
        return (depth >= low - half_bin) & (depth <= high + half_bin)
    mask = np.zeros(depth.shape, dtype=bool)
    for value in (float(v) for v in spec.split(",") if v.strip()):
        nearest = np.argmin(np.abs(depth - value))
        if abs(depth[nearest] - value) <= half_bin:
            mask[nearest] = True
        else:
            log.warning("Event depth %s m is outside the profile.", value)
    return mask


def read_events(path):
    """Return a list of (line number, start, stop, parameter, depth, comment)."""
    events = []
    with open(path, newline="", encoding="utf-8-sig") as f:  # -sig: Excel adds a marker
        reader = csv.reader(f, delimiter=";")
        header = [c.strip().lower() for c in next(reader, [])]
        if header[:len(COLUMNS)] != COLUMNS:
            raise ValueError("{}: the first line must be '{}'.".format(path, ";".join(COLUMNS)))
        for row in reader:
            if not any(c.strip() for c in row):
                continue
            try:
                start, stop, parameter, depth = (c.strip() for c in row[:4])
                begin = _seconds(start)
                end = _seconds(stop) if stop else np.inf
                if end < begin or not parameter:
                    raise ValueError
            except ValueError:
                log.warning("%s line %d not understood, skipped: %s", path.name, reader.line_num, ";".join(row))
                continue
            # a comment may itself contain semicolons
            events.append((reader.line_num, begin, end, parameter, depth, ";".join(row[4:]).strip()))
    return events


def apply_events(data, path):
    """Add bit 512 to the quality arrays of `data` for every event in the table."""
    available = [k[:-5] for k in data if k.endswith("_qual")]
    for line, start, stop, parameter, depth, comment in read_events(path):
        times = (data["time"] >= start) & (data["time"] <= stop)
        if not times.any():
            continue
        if parameter.lower() == "all":
            names = available
        else:
            names = [n.strip() for n in parameter.split(",") if n.strip()]
            for unknown in set(names) - set(available):
                log.warning("%s line %d: no variable '%s'.", path.name, line, unknown)
            names = [n for n in names if n in available]
        try:
            depths = _depth_mask(depth, data["depth"])
        except ValueError:
            log.warning("%s line %d: depth '%s' not understood, skipped.", path.name, line, depth)
            continue
        if not names or not depths.any():
            log.warning("%s line %d: nothing to flag.", path.name, line)
            continue
        for name in names:
            data[name + "_qual"][np.ix_(depths, times)] |= EVENT
        log.info("Event '%s': flagged %d time steps, %d depths (%s).",
                 comment[:60], times.sum(), depths.sum(), ", ".join(names))
