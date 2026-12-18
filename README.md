# Mad River Storm Pulse through a Synthetic Stream Network

This project routes the basin-wide effective-precipitation signal through the
Mad River directed reach network and synchronizes it with observed precipitation
and discharge.

## Reproduce in RStudio

Run from the project folder:

```r
install.packages(c("sf", "readr", "dplyr", "tidyr", "ggplot2", "patchwork", "magick", "ggnewscale", "knitr"))
source("Mad_River_Storm_Pulse_Animation_with_ArcGIS_Map.R")
quarto::quarto_render("index.qmd")
```

The ArcGIS export should be `data/Mad_River_Map.gpkg` with layers named
`reaches`, `watershed_boundary`, and optionally `gage`.

## Expected structure

```text
mad-river-project/
├── index.qmd
├── README.md
├── route_mad_river_pulse.R
├── Mad_River_Storm_Pulse_Animation_with_ArcGIS_Map.R
├── data/
│   ├── reaches.csv
│   ├── event_with_effective_precipitation.csv
│   ├── mad_river_top_event_hourly.csv
│   ├── storm_pulse_state.csv
│   └── Mad_River_Map.gpkg
└── outputs/
    ├── Mad_River_Storm_Pulse_ArcGIS_Map.gif
    ├── Mad_River_Storm_Pulse_ArcGIS_Map_static.png
    └── index.html
```
