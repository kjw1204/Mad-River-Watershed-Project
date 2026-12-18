# Mad River Storm Pulse Animation
# Kevin White | December 17, 2026 | Observed lag: 13 hours
#
# The network is displayed using light grayscale Strahler-order line widths.
# The routed storm pulse is the only blue overlay. Strahler order is not routed.

suppressPackageStartupMessages({
  library(sf)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(magick)
  library(ggnewscale)
})

project_dir <- Sys.getenv(
  "MAD_RIVER_PROJECT_DIR",
  unset = "C:/temp/mad_river_project"
)
setwd(project_dir)

map_file <- file.path(project_dir, "data", "MyProject5.gdb")
reach_layer <- "Reachlayer_ExportFeatures1"
boundary_layer <- "WatershedBoundaryStreamGage_ExportFeatures"

if (!file.exists(map_file)) {
  stop(
    "Cannot find the File Geodatabase at: ", map_file,
    "\nSet MAD_RIVER_PROJECT_DIR to the folder containing your project data."
  )
}

dir.create("outputs", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/frames", recursive = TRUE, showWarnings = FALSE)

reaches_csv <- read_csv(
  file.path(project_dir, "data", "reaches.csv"),
  show_col_types = FALSE
) %>%
  mutate(
    reach_id = trimws(as.character(reach_id)),
    from_node = trimws(as.character(from_node)),
    to_node = trimws(as.character(to_node))
  )

reaches_sf <- st_read(map_file, layer = reach_layer, quiet = TRUE) %>%
  st_transform(26910)

id_field <- intersect(
  c("reach_id", "ReachID", "REACH_ID", "Reach_Id", "ReachID_1"),
  names(reaches_sf)
)[1]

order_field <- intersect(
  c("strahler_order", "strahler_o", "StrahlerOrder", "STRAHLER_ORDER", "Strahler"),
  names(reaches_sf)
)[1]

if (is.na(id_field) || is.na(order_field)) {
  stop(
    "The ArcGIS reach layer must contain a reach ID field and a Strahler-order field.\n",
    "Available fields: ", paste(names(reaches_sf), collapse = ", ")
  )
}

reaches_sf <- reaches_sf %>%
  mutate(
    reach_id = trimws(as.character(.data[[id_field]])),
    strahler_order = as.integer(.data[[order_field]])
  )

boundary <- st_read(map_file, layer = boundary_layer, quiet = TRUE) %>%
  st_transform(st_crs(reaches_sf))

if (!setequal(reaches_sf$reach_id, reaches_csv$reach_id)) {
  stop(
    "The ArcGIS reach IDs do not match data/reaches.csv. Check the selected layer: ",
    reach_layer
  )
}

if (anyNA(reaches_sf$strahler_order) ||
    !all(reaches_sf$strahler_order %in% 1:5)) {
  stop("Strahler order must be non-missing integers from 1 through 5.")
}

library(lubridate)

parse_utc <- function(x) {
  if (inherits(x, "POSIXt")) {
    return(as.POSIXct(x, tz = "UTC"))
  }
  
  parse_date_time(
    as.character(x),
    orders = c(
      "ymd HMS z",
      "ymdT HMS z",
      "ymd HMS",
      "ymdT HMS",
      "ymd HMSOS z",
      "ymdT HMSOS z"
    ),
    tz = "UTC",
    quiet = TRUE
  )
}

effective <- read_csv(
  file.path(project_dir, "data", "event_with_effective_precipitation.csv"),
  show_col_types = FALSE
) %>%
  mutate(time = parse_utc(time))

hourly <- read_csv(
  file.path(project_dir, "data", "mad_river_top_event_hourly.csv"),
  show_col_types = FALSE
) %>%
  mutate(time = parse_utc(time))

pulse <- read_csv(
  file.path(project_dir, "data", "storm_pulse_state.csv"),
  show_col_types = FALSE
) %>%
  mutate(
    display_time = parse_utc(display_time),
    reach_id = trimws(as.character(reach_id))
  ) %>%
  select(display_time, reach_id, pulse_mm)

missing_effective <- sum(is.na(effective$time))
missing_hourly <- sum(is.na(hourly$time))
missing_pulse <- sum(is.na(pulse$display_time))

message("Missing effective times: ", missing_effective)
message("Missing discharge times: ", missing_hourly)
message("Missing pulse times: ", missing_pulse)

if (missing_effective > 0) {
  effective <- effective %>% filter(!is.na(time))
}

if (missing_hourly > 0) {
  hourly <- hourly %>% filter(!is.na(time))
}

if (missing_pulse > 0) {
  pulse <- pulse %>% filter(!is.na(display_time))
}

display_times <- seq(min(hourly$time), max(hourly$time), by = "1 hour")
peak_p <- effective %>% slice_max(precip_mm, n = 1, with_ties = FALSE)
peak_q <- hourly %>% slice_max(discharge_m3s, n = 1, with_ties = FALSE)
baseflow_m3s <- 669.5 * 0.028316846592
pulse_max <- max(effective$effective_precipitation_mm, na.rm = TRUE)

order_widths <- setNames(seq(0.35, 2.0, length.out = 5), as.character(1:5))
order_grays <- setNames(
  gray.colors(5, start = 0.94, end = 0.68),
  as.character(1:5)
)

make_frame <- function(current_time, frame_number) {
  
  pulse_now <- pulse %>%
    filter(display_time == current_time) %>%
    select(reach_id, pulse_mm)
  
  map_now <- reaches_sf %>%
    left_join(pulse_now, by = "reach_id") %>%
    mutate(
      pulse_mm = tidyr::replace_na(pulse_mm, 0)
    )
  
  map_now$pulse_norm <- if (pulse_max > 0) {
    pmin(map_now$pulse_mm / pulse_max, 1)
  } else {
    rep(0, nrow(map_now))
  }
  
  map_now$order_color <- unname(
    order_grays[as.character(map_now$strahler_order)]
  )
  
  network_panel <- ggplot() +
    geom_sf(
      data = boundary,
      fill = "#FFFFFF",
      color = "#D6DEE8",
      linewidth = 0.30,
      show.legend = FALSE
    ) +
    geom_sf(
      data = map_now,
      aes(
        linewidth = factor(strahler_order, levels = 1:5),
        color = order_color
      ),
      show.legend = TRUE
    ) +
    scale_linewidth_manual(
      values = order_widths,
      drop = FALSE,
      name = "Strahler order"
    ) +
    scale_color_identity(
      name = "Strahler order",
      breaks = unname(order_grays),
      labels = names(order_grays),
      guide = "legend"
    ) +
    ggnewscale::new_scale_color() +
    geom_sf(
      data = filter(map_now, pulse_mm > 0),
      aes(
        linewidth = factor(strahler_order, levels = 1:5),
        alpha = pulse_norm
      ),
      color = "#66CCFF",
      show.legend = FALSE
    ) +
    geom_sf(
      data = filter(map_now, pulse_mm > 0),
      aes(
        linewidth = factor(strahler_order, levels = 1:5),
        color = pulse_mm
      ),
      alpha = 1,
      show.legend = FALSE
    ) +
    scale_alpha_continuous(range = c(0.12, 0.78), guide = "none") +
    scale_color_gradient(
      low = "#5CCBFF",
      high = "#003B73",
      limits = c(0, pulse_max),
      name = "Pulse (mm)"
    ) +
    coord_sf(datum = NA) +
    labs(
      title = "Mad River watershed pulse",
      subtitle = format(current_time, "%Y-%m-%d %H:%M UTC")
    ) +
    theme_void() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold")
    )
  
  hydro_panel <- ggplot(hourly, aes(time, discharge_m3s)) +
    geom_line(color = "#173650", linewidth = 0.8) +
    geom_vline(xintercept = current_time, linetype = 2, color = "#B43D37") +
    geom_point(data = peak_q, size = 2.5, color = "#173650") +
    geom_hline(yintercept = baseflow_m3s, linetype = 3, color = "grey55") +
    labs(title = "Observed discharge", x = NULL, y = "Discharge (m³/s)") +
    theme_minimal(base_size = 10)
  
  precip_panel <- ggplot(
    filter(effective, !is.na(precip_mm)),
    aes(time, precip_mm)
  ) +
    geom_col(fill = "#2C7FB8", width = 3600 * 0.8) +
    geom_vline(xintercept = current_time, linetype = 2, color = "#B43D37") +
    geom_point(data = peak_p, size = 2.5, color = "#08519C") +
    labs(title = "Hourly precipitation", x = "UTC time", y = "Precipitation (mm/h)") +
    theme_minimal(base_size = 10)
  
  combined <- (network_panel | (hydro_panel / precip_panel)) +
    plot_layout(widths = c(1.35, 1), guides = "collect") +
    plot_annotation(
      title = "Mad River Storm Pulse through a Synthetic Stream Network",
      subtitle = "Kevin White | December 17, 2026 | Lag: 13 hours"
    ) &
    theme(legend.position = "bottom")
  
  frame_path <- sprintf(
    "outputs/frames/mad_river_map_frame_%04d.png",
    frame_number
  )
  ggsave(frame_path, combined, width = 14, height = 8, dpi = 120)
  frame_path
}



frames <- vapply(
  seq_along(display_times),
  function(i) make_frame(display_times[i], i),
  FUN.VALUE = character(1)
)

image_read(frames) %>%
  image_animate(fps = 5) %>%
  image_write("outputs/Mad_River_Storm_Pulse_ArcGIS_Map.gif")

file.copy(
  tail(frames, 1),
  "outputs/Mad_River_Storm_Pulse_ArcGIS_Map_static.png",
  overwrite = TRUE
)

message("Wrote outputs/Mad_River_Storm_Pulse_ArcGIS_Map.gif")
message("Wrote outputs/Mad_River_Storm_Pulse_ArcGIS_Map_static.png")

