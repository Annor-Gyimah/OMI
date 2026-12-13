# Surface drifter trajectories and Lagrangian model analysis, northern Gulf of Guinea, August–September 2025

Emmanuel Gyimah Annor (Department of Meteorology and Climate Science, KNUST, Kumasi, Ghana) and
Eric A. D'Asaro (Applied Physics Laboratory and School of Oceanography, University of Washington, Seattle, USA)

This repository holds the drifter data and the analysis code for the paper *Lagrangian Prediction of Surface Drifter
Trajectories in the Northern Gulf of Guinea: Skill Assessment and the Limits of an Operational Ocean Current Product
East of 2°E* (Annor and D'Asaro, in preparation). The paper compares the tracks of two surface drifters with
trajectories computed from the Copernicus Marine Service (CMEMS) 1/12° global analysis-forecast currents.

## Drifter data

Two MicroStar drifters (Pacific Gyre), which measure the current at about 1 m depth, were deployed off Accra, Ghana,
on 2 August 2025. They were deployed with the Ocean Margins Initiative (OMI) project at the University of Ghana. Both
drifted east towards the Niger Delta.

| File | Contents |
|---|---|
| `data/OMI_GulfOfGuinea_drifters_Aug-Sep2025.csv` | **Analysed record (use this file).** One row per GPS fix. Fixes taken aboard the release vessel and after recovery have been removed. |
| `DrifterData.txt` | Raw record as received from the drifters, including vessel and recovery fixes. |
| `drifter_cleaned_noShip.csv` | The analysed record in the format the analysis code reads. |

Columns of the analysed file:

| Column | Meaning |
|---|---|
| `drifter_id` | 1 or 2 |
| `time_utc` | Time of the GPS fix (UTC, ISO 8601) |
| `latitude_degN`, `longitude_degE` | GPS position (decimal degrees) |
| `battery_volts` | Battery voltage reported with the fix |
| `gps_quality_flag` | GPS quality flag reported by the drifter |

Record lengths: Drifter 1 from 2025-08-02 17:00 to 2025-09-03 14:00 UTC (2,083 fixes). Drifter 2 from
2025-08-02 18:01 to 2025-09-15 08:00 UTC (2,212 fixes). Fixes were every 5 minutes until the morning of 3 August,
every 10 minutes until about 20:00 UTC on 14 August, and every 2 hours after that.

## Analysis code

| Path | What it does |
|---|---|
| `figure_scripts/core.py` | Fourth-order Runge–Kutta particle integrator (hourly step; bilinear in space, linear in time), matching of model tracks to GPS fixes, separation statistics |
| `figure_scripts/build_fig*.py` | Rebuild the paper's figures |
| `figure_scripts/reanalysis_runs.py`, `verify_*.py` | Windage and restart experiments, and checks of the numbers quoted in the paper |
| `figure_scripts/prove_smallscale.py` | Compares current variability and model error west and east of 2°E |
| `lagrangian_*.ipynb`, `newQ1_separation_restart.ipynb`, `diag_*.ipynb`, `salinity_niger_delta_Q2_H3.ipynb`, `niger_delta_front_and_shelf_tests.ipynb` | Original analysis notebooks |
| `rk4_outputs/`, `euler_outputs/`, `rk4_windage_*/`, `restart_currents_only/`, `niger_delta_tests/` | Model trajectories and summary tables produced by the code |

`core.py` (and `build_fig7_fig8.py`) sets the working directory near the top. Change that path to where you cloned
the repository. Run `figure_scripts/reanalysis_runs.py` first: it writes `restart_currents_only/reanalysis_runs.pkl`,
which the figure and check scripts read.

## Third-party data (not included)

These files are large and come from their providers under the providers' own terms. Download them into the
repository folder with the file names the code expects:

- **CMEMS currents.** Global ocean physics analysis and forecast, hourly surface currents (`cmems_mod_glo_phy_anfc_0.083deg_PT1H-m`), Copernicus Marine Service, https://marine.copernicus.eu. See `cmems_download.ipynb`.
- **CMEMS salinity.** Global ocean physics multi-year product, daily sea-surface salinity (`cmems_mod_glo_phy_my_0.083deg_P1D-m`), Copernicus Marine Service.
- **ERA5 winds.** Hourly 10 m wind components from the Copernicus Climate Data Store, https://cds.climate.copernicus.eu. See `era5_download.ipynb`. You need your own CDS API key in `~/.cdsapirc`.
- **GEBCO 2025 bathymetry.** https://www.gebco.net.

## Licence

The drifter data and model outputs are released under the Creative Commons Attribution 4.0 International licence
(CC BY 4.0). The code is released under the MIT licence (see `LICENSE`).

## Acknowledgements

The drifters were deployed with the Ocean Margins Initiative (OMI) project, funded by Schmidt Sciences and carried out
with the University of Ghana. One drifter was donated by Pacific Gyre; the other was bought with internal funds from the
Applied Physics Laboratory, University of Washington.

## How to cite

Please cite the Zenodo record of this repository (the DOI is shown on the Zenodo page) and, once published, the
paper.
