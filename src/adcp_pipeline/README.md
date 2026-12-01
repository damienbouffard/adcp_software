# ADCP pipeline

DOLfYN reads every instrument; the scripts here only work on what it returns.

| File | Role |
|---|---|
| `read.py` | `dolfyn.read`, earth coordinates, deployment period, common variable names |
| `quality.py` | bit flags (Level 1) |
| `events.py` | manual event flags from the tables in `events/` |
| `level2.py` | masking, time averaging, smoothing, depth averages |
| `backscatter.py` | Sv (Mullison, 2017), Teledyne RDI only |
| `export.py` | NetCDF, same variables for all instruments (empty if not measured) |
| `turbulence.py` | dissipation rate from burst data (separate step) |
| `echosounder.py` | Signature echosounder, settings in `config/echo/` (separate step) |
| `plots.py` | overview figures of Level 2 in `figures/` |

Run from the repository root, with one or more deployment configurations:

    PYTHONPATH=src python -m adcp_pipeline src/adcp_pipeline/config/rdi150.json
    PYTHONPATH=src python -m adcp_pipeline src/adcp_pipeline/config/*.json

`--nens N` reads only the first N ensembles; `--out FOLDER` writes somewhere other than `data/`.
Tests: `PYTHONPATH=src python -m unittest discover tests`

Notes:
- Reading a Signature `.ad2cp` file writes a `.index` file next to it. Delete it if a read was interrupted.
- High-rate Aquadopp files need a lot of memory (9.5 GB for 1.2 million profiles).
- Keep the Nortek `.hdr` export next to Aquadopp `.PRF` files.

## Currents and turbulence (Aquadopp HR)

**Level 2 holds burst averages, for currents. It is not suitable for turbulence.**
Turbulence is computed by a separate script, `turbulence.py`.

- The Rotsee deployments record bursts of 512 samples at 2 Hz (about 256 s), one every 900 s.
- With `average_seconds: 900`, each Level 2 value is the mean of one burst, timed at the mean time of its
  samples. Nothing is measured between bursts.
- Samples failing the quality tests are removed first. A value is left empty if the valid samples are
  fewer than `min_valid_fraction` (0.5) of a full burst (here 256 of 512), read from the file.
- **Not all recordings have complete bursts.** In the Nortek exports, groups of samples with the full
  512 are 100% for M1, 91% for MI and 47% for MT (median group in MT: 26 samples). The short groups
  in MT are due to a battery problem during that deployment. Incomplete periods can therefore be empty in Level 2.
- All time series are averaged, including echo (in counts) and correlation. Heading, pitch and roll are
  averaged as angles. `mU` and `mdir` are computed from the averaged velocities. Level 2 has no
  quality-flag variables.
- Level 1 keeps every sample at 2 Hz in earth coordinates, with its quality flags. Values are not
  removed there, only flagged.
- Periods are counted from the first sample kept. With another burst schedule, or a `start` inside a
  burst, check `average_seconds`: a period could split a burst.

### Turbulence (structure function method)

    PYTHONPATH=src python -m adcp_pipeline.turbulence src/adcp_pipeline/config/rotsee_aquadopp_m1.json

It reads the raw file (along-beam velocities, not Level 1 earth velocities) and writes
`data/Level2/<name>/L2_TURB_*.nc` with, per beam, bin and burst: `epsilon`, `A`, `N`, `r2`.
Method (Wiles et al., 2006): D(r) = N + A r^(2/3) from velocity differences centred on each bin,
epsilon = (A / 2.1)^(3/2). Settings: `burst_period_s`, `min_samples`, `r_max_m` (largest separation).
Samples below `min_correlation` are removed.

Tested on synthetic turbulence only (dissipation recovered within a few percent). On real data:
- filter on the fit, for instance `r2` > 0.8 and `A` > 0;
- velocity ambiguity (phase wrapping) is not corrected;
- shear within `r_max_m` and surface waves raise `epsilon`; try several `r_max_m`;
- bins flagged for surface or bottom interference are not removed.

## Manual event flags

To remove a period you know to be bad (maintenance, divers, an obstacle), add a line to the
instrument's table `events/<name>.csv` and run the processing again. Raw data are not changed.

    start;stop;parameter;depth;comments
    20210625 07:29:00;20210625 17:33:00;All;All;Maintenance

- Times are **UTC** (Swiss time minus 1 h in winter, 2 h in summer), format `YYYYMMDD HH:MM:SS`,
  both ends included. Leave `stop` empty if the problem is still ongoing.
- `parameter`: `All`, or names such as `u,v,w`.
- `depth`: `All`, a range `3.8-10.6`, or values `10,12.5` in metres, as in the processed files. If a
  transducer depth is changed in the configuration, check the depths in the table.
- Flagged values get bit 512 in Level 1 and are empty in Level 2.
- Edit in a text editor: Excel may rewrite the dates.

The `RDI300`, `RDI600` and `RDI300_UP` tables were copied from the LeXPLORE repository
(`notes/events_*.csv`, commit 3788309). They are separate copies: add new events in both places or
agree on one. Events are not applied by `turbulence.py` or `echosounder.py`.

## Settings (`config/<deployment>.json`)
- `events`: table of manual flags, relative to the configuration file.
- `input`: folder under `data/Level0`; `file_pattern`; `name`: output folder.
- `transducer_depth_m`: `null` uses the depth or pressure sensor. A warning is given if the surface echo disagrees.
- `bottom_depth_m`: needed to flag bottom interference for down-looking instruments.
- `magnetic_declination_deg`: east positive; `null` applies nothing.
- `start`, `end` (optional, ISO UTC): restrict the period.
- `quality`: thresholds; a missing or `null` test is skipped. `min_correlation` is a fraction (0-1).
- `average_seconds`, `min_valid_fraction`: time averaging in Level 2.
- `smoothing`: `{"depth_bins", "time_steps", "min_valid"}` or `null`.
- `backscatter`: `{"power": "battery" or "mains", "kc_db_per_count", "noise_floor_counts"}` or `null`.
  Sound absorption is computed for fresh water from the transducer temperature (Francois and Garrison,
  1982); the temperature change along the profile is not accounted for. `alpha_db_per_m` fixes a value.
- Nortek: `profile_suffix` (`"_avg"` for the averaged profile), `frequency_khz`.

Starting values to confirm: Nortek correlation limits (Signature 0.5, Aquadopp 0.3), Aquadopp 900 s
averages, battery or mains power, and `kc` (0.45, instrument specific).
