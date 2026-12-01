# Input datasets

This directory contains the external observations and model products required to reproduce Figures 1–8 and A1–A4 of *Seasonal snow accumulation around Arctic pressure ridges and its relationship with sail geometry*. Paths below are relative to the repository root. Download and extract the original files into the indicated directories. Keep the filenames and capitalization shown here. Large external datasets are not included in the repository; cite their original providers and observe their licences. Repository-supplied manual inputs and colormaps belong in `inputs/`, not `data/`.

## Directory structure

```text
data/
├── README.md
├── als/
├── CS2/
├── GPS/
├── IS2/
├── rov/
├── SnowModel-LG/
├── Transect AR/
├── Transect ridge/
├── UMD-RDA_grid/
├── carra2_prec_2019.nc
├── carra2_prec_2020.nc
├── carra2_Ta_2019.nc
├── carra2_Ta_2020.nc
├── icemotion_daily_nh_25km_20190101_20191231_v4.1*.nc
├── MOSAiC_IMB_extended_v1.nc
├── precipitation_ARM_Matrosov_3h.csv
├── PS122-1_cont_surf_meteorology.tab
├── PS122-2_cont_surf_meteorology.tab
├── PS122-3_cont_surf_meteorology.tab
├── SnowMicroPen_MOSAiC.tab
├── uit_cs2-is2-ak_snow_depth_25km_v3.nc
└── tc-19-5111-2025-f02-web.png (optional diagnostic only)
```

The asterisk in a filename denotes a search pattern, not a literal character. Keep only one matching version of each product or survey unless otherwise specified.

## 1. Airborne laser scanner (ALS) — `data/als/`

**Source:** Hutter et al. (2023), [Merged grids of sea-ice or snow freeboard from helicopter-borne laser scanner during the MOSAiC expedition](https://doi.org/10.1594/PANGAEA.950896). Processing description: [Hutter et al. (2023)](https://doi.org/10.1038/s41597-023-02565-6).

Use the 0.5 m `fv2p0` NetCDF files listed below. The A-series requires 15 regional surveys and the C-series requires 12 Fort Ridge surveys; eight are shared, giving 19 unique files. The list is taken directly from `a01_calculate_modal_freeboard.m` and `c01_import_als.m`.

| Filename | Workflow |
|---|---|
| `awi-mosaic-l4-als-vq580-stere-0p50m-20191002T060527-20191002T064440-fv2p0.nc` | Regional |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20191020T010812-20191020T020722-fv2p0.nc` | Regional |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20191112T102816-20191112T105946-fv2p0.nc` | R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20191119T040215-20191119T045746-fv2p0.nc` | R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20191130T045020-20191130T053034-fv2p0.nc` | R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20191224T074016-20191224T091619-fv2p0.nc` | Regional and R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20191225T140809-20191225T154011-fv2p0.nc` | Regional and R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200107T092304-20200107T105236-fv2p0.nc` | Regional |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200116T063418-20200116T075650-fv2p0.nc` | R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200121T103600-20200121T122819-fv2p0.nc` | Regional and R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200128T063509-20200128T080711-fv2p0.nc` | Regional and R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200204T071527-20200204T091021-fv2p0.nc` | Regional and R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200212T085139-20200212T103142-fv2p0.nc` | Regional and R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200217T090040-20200217T104943-fv2p0.nc` | Regional and R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200227T115053-20200227T125254-fv2p0.nc` | Regional and R1 |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200321T081331-20200321T100825-fv2p0.nc` | Regional |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200408T082542-20200408T101815-fv2p0.nc` | Regional |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200423T074432-20200423T093134-fv2p0.nc` | Regional |
| `awi-mosaic-l4-als-vq580-stere-0p50m-20200510T135817-20200510T154321-fv2p0.nc` | Regional |

The regional preprocessing scripts generate the colocated grids and modal freeboard products under `processed/`. Retain the supplied QC masks in `inputs/`. See `project_paths.m` for an alternative external ALS folder.

## 2. ROV multibeam sonar — `data/rov/`

**Source:** [Katlein et al. (2022), Sea-ice draft during MOSAiC](https://doi.org/10.1594/PANGAEA.945846); [version 2.0 multibeam collection](https://doi.org/10.1594/PANGAEA.971872). See also [Anhaus et al. (2025)](https://doi.org/10.1038/s41597-025-05223-1).

The ten files expected by `c03_import_align_rov.m` are:

```text
PS122_2_18_19_20191231_ROV_MULTIBEAM_v1_new.tab
PS122_2_19_27_20200107_ROV_MULTIBEAM_v1_new.tab
PS122_2_20_23_20200114_ROV_MULTIBEAM_v1_new.tab
PS122_2_21_36_20200121_ROV_MULTIBEAM_v1_new.tab
PS122_2_22_45_20200128_ROV_MULTIBEAM_v1_new.tab
PS122_2_22_45_20200128_ROV_MULTIBEAM_v1_HR_new.tab
PS122_2_23_29_20200204_ROV_MULTIBEAM_v1_new.tab
PS122_2_24_70_20200211_ROV_MULTIBEAM_v1_new.tab
PS122_2_25_44_20200218_ROV_MULTIBEAM_v1_new.tab
PS122_3_29_14_20200225_ROV_MULTIBEAM_v2_HR_new.tab
```

Use the corresponding tab-delimited XYZ surveys with local X/Y coordinates and sea-ice draft in metres. The code expects the exact listed filenames and column headers. **Version check:** confirm that the downloaded files correspond to these local `_new.tab` files, including both 28 January surveys and the HR products. The repository archive did not include these raw files, so their equivalence to the public downloads has not been established. Do not silently substitute a different survey version.

## 3. Magnaprobe measurements — `data/Transect ridge/` and `data/Transect AR/`

**Source:** Itkin et al. (2021), [Magnaprobe snow and melt pond depth measurements from the 2019–2020 MOSAiC expedition](https://doi.org/10.1594/PANGAEA.937781).

### Fort Ridge (Figure 4)

Extract the following survey folders and measurement CSVs, retaining their exact paths (`c06_figure3.m`):

```text
Transect ridge/
├── FR1-1 20200108-PS122-2_19-107/
│   └── magna+gem2-transect-20200108_PS122-2_19-107_ridgeFR1.csv
├── FR1-2 20200119-PS122-2_20-124/
│   └── magna+gem2-transect-20200119_PS122-2_20-124_ridgeFR1.csv
└── FR1-3 20200221PS122-2_25-122/
    └── magna+gem2-transect-20200221_PS122-2_25-122_ridgeFR1.csv
```

### Allie's Ridge (Appendix Figure A3)

Place the original measurement and corresponding corrected ICECS coordinate-track CSVs together within their original survey subfolders under `Transect AR/`. The public PANGAEA record describes corrected local-coordinate tracks. `d02_prepare_allies_magnaprobe.m` discovers the files recursively and requires these naming patterns:

- `magna+gem2-transect-*_ridgeA1.csv` (or `ridgeA2.csv`, `ridgeA3.csv`)
- `magnaprobe-transect-*_ridgeA1-track-icecs-xy_corr.csv` (or corresponding A2/A3 name)

The portion represented by `*` must match in each pair. The code expects ten visits:

| Ridge | Survey dates (2020) |
|---|---|
| A1 | 17 January, 31 January, 28 February, 10 April |
| A2 | 12 February, 28 February, 10 April |
| A3 | 12 February, 28 February, 10 April |

The code matches timestamps between the two files. Preserve the original timestamp and coordinate columns. The reviewed registration offsets are supplied separately as `inputs/allies_profile_offsets.csv`; these are distinct from the original corrected ICECS tracks.

## 4. Buoy drift trajectories — `data/GPS/`

**Source:** Bliss et al., [MOSAiC Distributed Network drift tracks (Arctic Data Center)](https://doi.org/10.18739/A2KP7TS83); [data paper](https://doi.org/10.1038/s41597-023-02311-y).

Extract the two buoy trajectory CSVs ending in `2019P158.csv` and `2019I3.csv`. Only one file matching each pattern should be present. `b01_mosaic_trajectory.m` combines the tracks and extends them backward using NSIDC ice motion.

## 5. Sea-ice motion — `data/`

**Source:** Tschudi et al. (2025), [Polar Pathfinder Daily 25 km EASE-Grid Sea Ice Motion Vectors, version 4.1 (NSIDC-0116)](https://doi.org/10.5067/INAWUWO7QH7B).

Download the Northern Hemisphere 2019 annual NetCDF matching `icemotion_daily_nh_25km_20190101_20191231_v4.1*.nc`. Used for the backward extension of the MOSAiC drift trajectory to 1 August 2019.

## 6. SnowModel-LG — `data/SnowModel-LG/`

**Source:** Liston et al. (2021), [Lagrangian Snow Distributions for Sea-Ice Applications, version 1 (NSIDC-0758)](https://doi.org/10.5067/27A0P5M6LZBI).

Download both snow-depth NetCDFs:

```text
SM_snod_MERRA2_01Aug1980-31Jul2021_v01.nc
SM_snod_ERA5_01Aug1980-31Jul2021_v01.nc
```

Used in Figures 2 and 8. The comparison in Figure 8 uses the original record through July 2021; later extensions are not necessary for the manuscript figures.

## 7. KuLa snow depth — `data/`

**Source:** Landy (2024), [University of Tromso Arctic Ocean freeboard and snow depth product from CryoSat-2, AltiKa and ICESat-2](https://doi.org/10.5281/zenodo.13774843).

Download `uit_cs2-is2-ak_snow_depth_25km_v3.nc`. Keep it directly under `data/` so both the B- and E-series workflows can find it.

## 8. CryoSat-2 — `data/CS2/`

**Source:** Landy et al. (2026), [Year-round Arctic sea ice thickness from CryoSat-2 Baseline-E observations 2010–2025, version 2.0](https://doi.org/10.21334/NPOLAR.2026.6581F94E).

Download the Northern Hemisphere biweekly 80 km polar-stereographic NetCDFs covering August 2019–May 2020, matching:

```text
uit_sit_smlg_biweekly_v2north_polarstereo_80km_*_v2p0.nc
```

Keep the original date suffixes. The code samples the thickness, freeboard and ice-type fields along the MOSAiC trajectory.

## 9. ICESat-2 ATL20 — `data/IS2/`

**Source:** Petty et al. (2025), [ATLAS/ICESat-2 L3B Daily and Monthly Gridded Sea Ice Freeboard, version 5](https://doi.org/10.5067/ATLAS/ATL20.005).

Download Northern Hemisphere ATL20-01 HDF5 files spanning August 2019–May 2020 (`ATL20-01_*.h5`). Retain original filenames and use version 5 consistently. Access may require an Earthdata Login. Used by `b07_icesat2.m`.

## 10. UMD-RDA ridge geometry — `data/UMD-RDA_grid/`

**Source:** Duncan and Farrell (2026), [Gridded 25 km Arctic sea ice deformation data](https://doi.org/10.1594/PANGAEA.990274).

Download monthly 25 km NetCDF files for the seven ice seasons from August 2018 to May 2025 (all available months needed for the plotted seasons). The E-series searches recursively for filenames containing `UMDRDA`, `25000M`, and a six-digit `YYYYMM` date. Keep only one file per month. Required T60 fields include `sail_D_T60`, `sail_H_T60`, `sail_W_T60`, their count fields, and grid coordinates. The code applies the latitude and orientation corrections; do not pre-correct the downloaded widths.

## 11. CARRA2 — `data/`

**Source:** Pelt et al. (2025), [Pan-Arctic regional reanalysis sub-daily data](https://doi.org/10.24381/f5effe24), [CDS download form](https://cds.climate.copernicus.eu/datasets/reanalysis-pan-carra?tab=download).

The expected local NetCDF names are:

| Local file | Required variable(s) | Period needed |
|---|---|---|
| `carra2_prec_2019.nc` | Total precipitation (`tp`) and time integral of total solid precipitation flux (`titspf`) | August–December 2019 |
| `carra2_prec_2020.nc` | Same | January–May 2020 |
| `carra2_Ta_2019.nc` | 2 m air temperature | August–December 2019 |
| `carra2_Ta_2020.nc` | 2 m air temperature | January–May 2020 |

Use sub-daily data, NetCDF format, geographic coverage including the entire MOSAiC drift trajectory for the study period, and retain valid times, latitude, longitude and units. See `b02_carra2_precipitation.m` and `b06_air_temperature.m`. **Exact retrieval settings:** the original CDS request (bounding box, product type, forecast lead times and sampling times) is not contained in the supplied archive. Record the original request or provide the exact four NetCDFs in a persistent data archive before claiming exact reproduction from downloads. The local filenames alone do not define the extraction.

## 12. Ice mass balance buoys — `data/`

**Source:** Salganik (2026), [MOSAiC ice mass balance buoy observations: snow and ice thickness, interfaces and temperature](https://doi.org/10.5281/zenodo.23406150).

Required filename: `MOSAiC_IMB_extended_v1.nc`. Used by `b03_imb_processing.m` and `b04_snow_depth.m`, including non-ridge snow-depth estimates and the Appendix A4 reconstruction. Verify that the archived file matches this exact version.

## 13. SnowMicroPen — `data/`

**Source:** Wagner et al. (2021), [Snow water equivalent retrievals from SnowMicroPen data from MOSAiC Leg 1–Leg 3](https://doi.org/10.1594/PANGAEA.927460).

Required local filename: `SnowMicroPen_MOSAiC.tab`. Retain the tab-delimited data and header expected by `b04_snow_depth.m`. If the public download has a different name, rename the corresponding file; if it is a collection of separate files, document the original merge/export instead of assuming they are interchangeable.

## 14. KAZR precipitation — `data/`

**Source:** Itkin and Liston (2025), [scripts, input datasets and model output](https://doi.org/10.5281/zenodo.15089579); measurement methodology: [Matrosov et al. (2022)](https://doi.org/10.1525/elementa.2021.00101).

Required filename: `precipitation_ARM_Matrosov_3h.csv`. Extract the corresponding three-hourly precipitation file from the source archive. `b09_Fig1_forcing.m` reads year, month, day and hour from columns 1–4 and precipitation from column 7. Keep this layout. A daily precipitation product is not a substitute.

## 15. Polarstern surface meteorology — `data/`

**Source:** Schmithüsen (2021), continuous meteorological surface measurements during Polarstern cruises:

| Required filename | Dataset |
|---|---|
| `PS122-1_cont_surf_meteorology.tab` | [PS122/1](https://doi.org/10.1594/PANGAEA.935221) |
| `PS122-2_cont_surf_meteorology.tab` | [PS122/2](https://doi.org/10.1594/PANGAEA.935222) |
| `PS122-3_cont_surf_meteorology.tab` | [PS122/3](https://doi.org/10.1594/PANGAEA.935223) |

Download the tab-delimited data with headers. Used by `b06_air_temperature.m`.

## 16. Optional map-registration diagnostic — `data/`

`tc-19-5111-2025-f02-web.png` is used by `diagnostics/c12_diagnostic_SYI_map_registration.m`, not the main figure workflows. Source: Itkin and Liston (2025), [Figure 2](https://tc.copernicus.org/articles/19/5111/2025/#&gid=1&pid=2), [article DOI](https://doi.org/10.5194/tc-19-5111-2025). Download the original figure PNG from the article page if running that diagnostic. The fixed SYI mask used by the main analysis is already supplied in `inputs/`.

## Reproduction notes

The raw input names and locations above were checked against the MATLAB scripts. Dataset links identify the cited source products; not every downloadable file has been independently inspected. Resolve the specific version/export questions above using the original input files before publishing this documentation as final. The repository's `run_all.m` generates processed products and manuscript figures; see the root README for workflow instructions. No original data files are supplied with this README.
