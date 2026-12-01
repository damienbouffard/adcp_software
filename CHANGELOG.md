# Changelog

## 2026-12-01

### Manual event flags
- New `events.py` and one table per instrument in `src/adcp_pipeline/events/` (bit 512), same format
  as LeXPLORE. The LeXPLORE tables for RDI300, RDI600 and RDI300_UP are copied in.

### Absorption and smoothing
- `Sv`: sound absorption from transducer temperature (Francois and Garrison, 1982, fresh water)
  instead of the nominal river values of Mullison. Published LeXPLORE `Sv` used the nominal values.
- Smoothing off for the Zug RDI150: only the LeXPLORE configurations smooth.

### Turbulence, echosounder, down-looking, plots
- New `turbulence.py` (structure function method), tested on synthetic data (`tests/test_turbulence.py`).
- New `echosounder.py` for Signature echo data; Signature burst data go through the main pipeline.
- Down-looking Aquadopp: rows 2 and 3 of the beam matrix change sign (Nortek `Transform.m`).
- New `plots.py`.
- DOLfYN: full read of a dual-profile Signature file with string records no longer fails.

### Format compared with the Datalakes example files (LéXPLORE RDI300, 2020)
- Added `time_qual`, `Er` in Level 1, `cabled`, `references`, `history`; unlimited time dimension.
- All Level 1 variables equal those of the example (the pipeline keeps 2 more ensembles).
- Level 2 differs where the method differs: centred smoothing and no gap filling (`u`, `v`, `w`,
  `vel_mag`), range in the last quarter of the bin (`Sv`, up to 1.4 dB).

### LéXPLORE settings
- Transducer depth from the surface echo: RDI300 up 87.8 m (was 81); RDI600 (was 26) 28.4 m until
  16 July 2026 and 31.5 m from 20 July (two configuration files; 17-19 July not processed). These
  values apply to the sample files only, about 1 m uncertainty.
- Magnetic declination for Pully (WMM): about 3.2 deg E in 2026. The published data have none.
- Output folders named as in Datalakes (`RDI300`, `RDI600`, `RDI300_UP`).

### Decision: currents and turbulence are processed separately
- Level 2 of high-rate (Aquadopp HR) data holds burst averages (900 s), for currents only.
- Turbulence will be computed from Level 1 in a separate script (not written yet).
- Documented in `src/adcp_pipeline/README.md` and in the `processing` attribute of Level 2 files.
- Fixed: the minimum valid fraction is counted against the full burst length, so a few samples from an
  incomplete burst no longer give a value.

### Pipeline extended to all instruments
- One reader on top of DOLfYN for RDI, Signature (averaged profile) and Aquadopp HR; one configuration
  file per deployment in `src/adcp_pipeline/config/`.
- Output variables are the same for all instruments; missing quantities are left empty.
- New: warning when the surface echo disagrees with the transducer depth, optional time averaging in
  Level 2, several configurations in one run.
- LéXPLORE configurations follow the depths, smoothing and mains power of the LéXPLORE pipeline.
- Not supported: down-looking Aquadopp, Signature burst (HR) and echosounder data, moving platforms,
  `Sv` for Nortek.

### DOLfYN: new reader for the Nortek Aquadopp HR profiler (`.PRF`)
- Profile records `0x2a` in `io/nortek.py` and `io/nortek_defs.py`; rotations use the AWAC functions
  (`rotate/api.py`).
- Matches Nortek's text exports (velocity, amplitude, correlation, sensors, time, range) for the first
  20000 profiles of three deployments; full files give the profile counts in the exports.
  Test: `tests/test_aquadopp.py`.
- The blanking distance is not in the binary file: taken from the `.hdr` export if present, else from two
  known settings, else estimated with a warning.
- Limits: HR mode only (2 MHz tested).
- Earth coordinates agree with the formulas of Nortek's `Transform.m` applied to the text exports (about
  1e-5 m/s), for up- and down-looking records. Not compared with an ENU export from Nortek software.
- One orientation (up or down) is used per file: samples recorded before deployment in the other
  position are rotated wrongly. `nens=(start, end)` ignores `start` for these classic Nortek files.

### DOLfYN: Nortek Signature reading (`src/dolfyn_1_3_0_modified/`)
- Instruments without AHRS: orientation matrix computed from heading, pitch and roll (`io/nortek2.py`).
- Averaged files (`*_avgd.ad2cp`): each record is its own ensemble (`io/nortek2_lib.py`).
- Records with a 12-byte header (raw echosounder) are handled (`io/nortek2.py`, `io/nortek2_lib.py`).
- Averaged + echosounder files without burst data: empty slots removed, time axis taken from the
  averaged records (`io/nortek2.py`).
- Checked by reading the first records of sample files only. Values were not compared with Nortek software,
  and DOLfYN's own tests were not run (their data are not downloaded).

### Backscatter and 150 kHz settings
- Backscatter is now a separate module, `src/adcp_pipeline/backscatter.py`.
- Range is taken in the last quarter of the bin (bin centre + 1/4 bin). The LéXPLORE code subtracts the 1/4 bin.
- `rdi150.json`: Mullison (2017) constants and magnetic declination 3.59 deg E (Lake Zug, July 2026,
  World Magnetic Model 2025).

### Added
- `src/adcp_pipeline/`: Level 0 to Level 2 processing, first version for the Teledyne RDI 150 kHz.
  Reading (DOLfYN), quality flags, smoothing, derived variables and NetCDF export.
- `src/adcp_pipeline/config/rdi150.json`: instrument settings and thresholds.
- `tests/test_pipeline.py`: tests on synthetic data.
- `src/dolfyn_1_3_0_modified/`: modified DOLfYN 1.3.0, copied from the LéXPLORE ADCP repository.

### Changed
- `environment.yml`: Python 3.10 and pinned versions (NumPy below 2), DOLfYN installed from `src/`.

### Differences from the LéXPLORE processing
The pipeline follows its variable names, flag bits and thresholds, with these changes:
- The moving average is centred (the original stores it at the start of the window).
- Flagged values stay empty in Level 2 (the original can fill them from neighbours).
- The deployment period comes from the depth sensor, not from correlation.
- Transducer depth comes from the depth sensor unless set in the configuration.
- No failure when no depth bin reaches the surface sidelobe zone.
- Backscatter is empty, not -inf, where the echo does not exceed the noise floor.
- The range test also flags missing values.

### Not done yet
- `Sv`: `kc`, noise floor, power supply type and absorption at lake temperature still to be confirmed.
- The Level 2 format has not been checked against Datalakes requirements.
