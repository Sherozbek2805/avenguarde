# Where Earth is least different from the Moon and Mars: code and data

Code and data of the paper

> Sherozbek Uktamov (2026). *Where Earth is least different from the Moon and Mars: a global, quantitative search for terrestrial analogues.*

The study ranks all ice-free land of Earth (3.2 million cells of about 7 km) by its difference from a place on the Moon or Mars.
The difference is a dissimilarity index built from terrain, surface temperature and rock composition.
The targets of the paper are nine candidate landing regions near the south pole of the Moon, all 47 Exploration Zones proposed for Mars in 2015,
and 2,700 random circles on each world.

## The four archives

The archives are on Zenodo: https://doi.org/10.5281/zenodo.25790231

Unpack all four into the same folder. They share one folder layout, and the code expects it.

| Archive | Size unpacked | What it holds |
|---|---|---|
| `...-code.zip` | 38 MB | The code, the targets, the list of known analogue places, and the result files behind every table of the paper |
| `...-cube.zip` | 3.5 GB | The gridded variables of Earth, the Moon and Mars, and their scaled and whitened form |
| `...-maps.zip` | 1.6 GB | The rank map of Earth for each of the 56 targets, the mean maps, and one sample of 2,700 random circles per world |
| `...-figures.zip` | 98 MB | The figures of the paper |

`FILES.json` lists every file of every archive. `SHA256SUMS.txt` on the record page gives the checksum of each archive.

The GitHub repository (https://github.com/Sherozbek2805/avenguarde) holds the code, the result files, the figures and the cube.
It does not hold the rank maps, which are too large for GitHub, and four cube files over 100 MB
(`cube/phase4/minmax_earth_moon.npy`, `minmax_earth_mars.npy`, `minmax_mars.npy`, `percentiles.npy`).
Take these from the Zenodo archives, or write the four cube files again with `python build/phase4a_percentile.py`
and `python build/phase4b_minmax_scale.py`.

## What you can do with them

**1. Read the results.** The numbers of the paper are in `paper/results/*.json`. The rank maps are NumPy files on the HEALPix grid of Earth
(nside 1024, NESTED order). A rank is the share of ranked cells that are less different than this cell: 0 is the least different cell.

- Moon: `runs/moon_<region>__all_variables/rank_combined_nside1024.npy`, one file per region, a value for every cell of the grid (NaN = not ranked).
- Mars: `cube/_work/mars_all_zones/standing32.npy`, 47 rows (the zones, in the order of `names` in `standing.npz`) by 3,245,417 ranked cells, in percent.
  The grid cell of each column is in `standing.npz` under `epix`. `paper/mars_runs.py` reads both files for you.

**2. Make the tables and figures again from the stored maps** (code + maps + cube, a normal laptop, minutes):

```
pip install -r requirements.txt
python paper/section31_all_zones.py          # tables of Section 3.1 for the 47 zones
python paper/figures/fig_regions.py          # regional maps of the best and the least similar ground
python paper/figures/fig_heatmaps.py         # world maps of the rank
```

**3. Search Earth for a target yourself** (code + cube, a normal laptop):

```
python engine/run.py moon "Slater Plain"
python engine/run.py mars "Jezero crater"
```

Each run writes `runs/<world>_<target>__<system>/` with the rank map and `output.json`. The engine also takes a target that you draw yourself
(`contract/README.md`).

The searches for the 47 zones, the random circles and the sensitivity tests use a faster path on a graphics card
(`paper/mars_all_zones.py`, `paper/target_sample.py`, `paper/multiverse.py`). They need an NVIDIA card and the package `cupy`.
The fast path gives the same ranks as the engine; this was checked on nine engine runs.

**4. Build the grid again from the raw data.** The scripts are in `build/` (`phase1_dems.py` to `phase4d_targets.py`, in this order).
The raw data are public but large (about 40 GB) and are not in these archives. Section 2.3 of the paper and `SOURCES.md` say where each one comes from.

## Which script is behind which part of the paper

| Part of the paper | Scripts | Result files |
|---|---|---|
| Targets (2.1) | `paper/all_zones.py`, `build/targets.py`; tables in `sources/` and `contract/targets_*.json` | `paper/results/mars_all_zones.json` |
| Grid and variables (2.3–2.6) | `build/phase1_dems.py` … `build/phase4d_targets.py`, `build/composition_*.py`, `build/phase3f_mars_temperature.py`, `build/filters_earth.py`, `build/reference_mask.py` | `cube/*.json`, `cube/healpix/`, `cube/phase4/` |
| Search (2.7) | `engine/analog_engine.py`, `engine/run_all.py` (Moon), `paper/mars_all_zones.py` (47 zones), `paper/target_sample.py` (random circles) | `runs/`, `cube/_work/` |
| Search results (3.1) | `paper/section31_all_zones.py`, `paper/results_section31_extras.py`, `paper/results_tables.py` | `section31_all_zones.json`, `section31_extras.json`, `best_worst_tables.json`, `regional_figures.json` |
| Evaluation (3.2) | `paper/validation_main.py`, `paper/validation_mars_all_zones.py`, `paper/section32_all_zones.py` | `validation_main.json`, `validation_main_mars_all_zones.json`, `section32_all_zones.json` |
| Inputs (3.3) | `paper/results_inputs.py`, `paper/target_values.py`, `paper/fill_rule_all_zones.py`, `paper/polar_rerun_compare.py` | `inputs_extract.json`, `target_values.json`, `fill_rule_all_zones.json` |
| Sensitivity (3.4) | `paper/multiverse.py --single`, `paper/stress_tests.py` | `multiverse_moon.jsonl`, `multiverse_mars_all_zones.jsonl` and their `_meta.json` |
| Figures | `paper/figures/*.py` | `paper/figures/` |

The other scripts in `paper/` are earlier checks that were made during the work and are not reported in the paper. They are kept so that nothing is hidden.

## Requirements

Python 3.11 or later and the packages in `requirements.txt` (NumPy, SciPy, Astropy, astropy-healpix, Matplotlib, Pillow, jsonschema).
Only some scripts need more: `cupy` for the graphics-card scripts named above, and `rasterio` for the scripts that read the raw elevation files.

## Things to know

- **The grid.** HEALPix, NESTED order. Earth has nside 1024, Mars 512 and the Moon 256, so a cell is 6 to 7 km wide on each world.
- **A Mars zone** is every cell whose center is within 100 km (great circle, radius 3396.2 km) of the center of the zone.
  Four of the 47 centers are not written in the text of the proposals and were measured on their maps (`sources/mars_ez_2015/`).
- **Lakes.** The ranked land of Earth still holds some lake surface (a part of the Caspian Sea, Lake Ontario, Lake Winnipeg).
  These cells rank among the least similar ground. They do not affect the best ground or the evaluation.
- **Figures of the targets** are drawn from the raw elevation files (LOLA and MOLA), which are not in the archives.
- The satellite pictures in `paper/figures/3.1_search_results/best_sites/` are Sentinel-2 cloudless 2016 by EOX IT Services GmbH
  (contains modified Copernicus Sentinel data 2016), CC BY 4.0.

## Licence and sources

The code is under the MIT licence (`LICENSE`). The data and figures made in this study are under CC BY 4.0.
The gridded variables are derived from public data of NASA, the USGS and other providers, which are listed with their references in Section 2.3
of the paper and in `SOURCES.md`. Please cite the original data as well when you use a layer.

## How to cite

Please cite the paper and this record. `CITATION.cff` holds the details.

> Uktamov, S. (2026). *Where Earth is least different from the Moon and Mars: code and data* (version 1.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25790231
