"""Volume backscatter Sv [dB], independent of how the data were read.

Mullison, J. (2017). Backscatter estimation using broadband acoustic Doppler
current profilers - updated. Equation 3.
"""
import logging

import numpy as np

log = logging.getLogger(__name__)

# Mullison (2017), Table 2: C for 25% and 6% bandwidth [dB], P_DBW on battery and mains [dB],
# Rayleigh distance [m]. Table 4: absorption of river water [dB/m].
RDI_WORKHORSE = {
    150: {"C_db": (-153.75, -161.01), "battery": 15.1, "mains": 18.6, "rayleigh": 1.68, "alpha": 0.006},
    300: {"C_db": (-140.87, -151.64), "battery": 14.0, "mains": 17.5, "rayleigh": 0.87, "alpha": 0.025},
    600: {"C_db": (-139.09, -149.14), "battery": 9.0, "mains": 12.5, "rayleigh": 1.75, "alpha": 0.098},
    1200: {"C_db": (-129.44, -139.57), "battery": 4.8, "mains": 8.3, "rayleigh": 1.71, "alpha": 0.392},
}


def sv_mullison(echo, temp, zrange, cell_size, beam_angle, xmit_length,
                C_db, Pdbw_db, alpha_db_per_m, rayleigh_distance_m,
                kc_db_per_count, noise_floor_counts):
    """Sv for each beam.

    Parameters
    ----------
    echo : (beam, range, time) echo intensity [counts]
    temp : (time,) transducer temperature [degC]
    zrange : (range,) vertical distance to the bin centres [m]
    cell_size : bin size [m]
    beam_angle : beam angle from the instrument axis [deg]
    xmit_length : transmit pulse length [m]

    Bins closer than pi/4 times the Rayleigh distance, and samples at or below
    the noise floor, are NaN.
    """
    echo = np.asarray(echo, dtype=float)
    zrange = np.asarray(zrange, dtype=float)
    # Workhorse and QuarterMaster: range in the last quarter of the bin, along the beam
    along_beam = (zrange + 0.25 * cell_size) / np.cos(np.radians(beam_angle))
    usable = zrange >= np.pi / 4 * rayleigh_distance_m
    r = along_beam[usable][None, :, None]

    power = 10 ** (kc_db_per_count * (echo[:, usable, :] - noise_floor_counts) / 10) - 1
    power[power <= 0] = np.nan
    sv = np.full(echo.shape, np.nan)
    sv[:, usable, :] = (C_db + 10 * np.log10((np.asarray(temp)[None, None, :] + 273.16) * r ** 2)
                        - 10 * np.log10(xmit_length) - Pdbw_db
                        + 2 * alpha_db_per_m * r + 10 * np.log10(power))
    return sv


def backscatter(data, meta, config):
    """Sv averaged over the beams and the noise floor used. NaN if not configured.

    Configuration: {"power": "battery" or "mains", "kc_db_per_count": 0.45,
    "noise_floor_counts": null, "alpha_db_per_m": optional override}. Teledyne RDI only.
    """
    empty = np.full(data["u"].shape, np.nan, dtype=np.float32), np.nan
    settings = config.get("backscatter")
    if not settings or meta["make"] != "TRDI":
        log.info("Sv left empty: no backscatter model for this instrument or configuration.")
        return empty

    constants = RDI_WORKHORSE[int(meta["beam_freq"])]
    noise = settings.get("noise_floor_counts")
    if noise is None:
        noise = meta["echo_min"]
    echo = np.stack([data["echo{}".format(i)] for i in range(1, 5)])
    sv = sv_mullison(
        echo, data["temp"], data["zrange"], meta["cell_size"], meta["beam_angle"], meta["xmit_length"],
        C_db=constants["C_db"][int(meta["bandwidth"])],  # 0: 25 %, 1: 6 %
        Pdbw_db=constants[settings["power"]],
        alpha_db_per_m=settings.get("alpha_db_per_m", constants["alpha"]),
        rayleigh_distance_m=constants["rayleigh"],
        kc_db_per_count=settings.get("kc_db_per_count", 0.45),
        noise_floor_counts=noise)
    return sv.mean(axis=0).astype(np.float32), noise
