# Mad River effective precipitation and network pulse routing

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(lubridate)
})

# -----------------------------------------------------------------------------
# Project settings
# -----------------------------------------------------------------------------

project_dir <- "C:/temp/mad_river_project"
setwd(project_dir)

dir.create("data", showWarnings = FALSE, recursive = TRUE)

precip_file <- file.path(project_dir, "data", "hads.csv")
reach_file <- "data/reaches.csv"

event_start <- ymd_hm(
  "2016-12-14 03:00",
  tz = "UTC"
)

event_end <- ymd_hm(
  "2016-12-15 11:00",
  tz = "UTC"
)

display_end <- event_end + hours(36)

runoff_coefficient <- 0.371384
effective_velocity_m_s <- 0.945835
alpha_hr_per_m <- 1 / (3600 * effective_velocity_m_s)

if (!file.exists(precip_file)) {
  stop("Precipitation file not found: ", precip_file)
}

if (!file.exists(reach_file)) {
  stop("Reach file not found: ", reach_file)
}

# -----------------------------------------------------------------------------
# Read raw precipitation and create the effective-precipitation table
# -----------------------------------------------------------------------------

raw_precip <- read_csv(
  precip_file,
  show_col_types = FALSE
) %>%
  mutate(
    time = parse_date_time(
      as.character(utc_valid),
      orders = c(
        "ymd HMS",
        "ymd HM",
        "ymd HMSz",
        "ymd HMz"
      ),
      tz = "UTC",
      quiet = TRUE
    ),
    PPHRGZ = parse_number(as.character(PPHRGZ))
  ) %>%
  filter(!is.na(time))

hourly_precip <- raw_precip %>%
  filter(
    time >= event_start,
    time <= event_end
  ) %>%
  mutate(
    time = floor_date(time, "hour"),
    PPHRGZ = pmax(PPHRGZ, 0)
  ) %>%
  group_by(time) %>%
  summarise(
    precip_mm = sum(PPHRGZ, na.rm = TRUE) * 25.4,
    .groups = "drop"
  )

event <- tibble(
  time = seq(
    event_start,
    event_end,
    by = "1 hour"
  )
) %>%
  left_join(hourly_precip, by = "time") %>%
  mutate(
    # The supplied event has one blank hourly precipitation record.
    # It is treated as 0 mm after inspection of the event record.
    precip_mm = replace_na(precip_mm, 0),
    runoff_coefficient = runoff_coefficient,
    effective_precipitation_mm =
      runoff_coefficient * precip_mm
  )

if (any(event$effective_precipitation_mm < 0)) {
  stop("Effective precipitation contains negative values.")
}

if (any(event$effective_precipitation_mm > event$precip_mm + 1e-8)) {
  stop("Effective precipitation exceeds precipitation.")
}

write_csv(
  event,
  "data/event_with_effective_precipitation.csv"
)

metrics <- tibble(
  metric = c(
    "Total precipitation depth (mm)",
    "Total effective precipitation depth (mm)",
    "Runoff coefficient",
    "Maximum effective precipitation (mm)",
    "Time of maximum effective precipitation"
  ),
  value = c(
    sum(event$precip_mm),
    sum(event$effective_precipitation_mm),
    runoff_coefficient,
    max(event$effective_precipitation_mm),
    format(
      event$time[which.max(event$effective_precipitation_mm)],
      "%Y-%m-%d %H:%M UTC"
    )
  )
)

write_csv(
  metrics,
  "data/event_with_effective_precipitation_summary.csv"
)

# -----------------------------------------------------------------------------
# Read the directed reach network
# -----------------------------------------------------------------------------

reaches <- read_csv(
  reach_file,
  show_col_types = FALSE
) %>%
  transmute(
    reach_id = as.character(reach_id),
    from_node = as.character(from_node),
    to_node = as.character(to_node),
    length_m = as.numeric(length_m)
  ) %>%
  mutate(
    travel_time_hr = length_m * alpha_hr_per_m,
    lookup_delay_hr = round(travel_time_hr)
  )

if (anyDuplicated(reaches$reach_id)) {
  stop("reach_id values must be unique.")
}

if (any(is.na(reaches$from_node) | is.na(reaches$to_node))) {
  stop("from_node and to_node cannot contain missing values.")
}

if (any(is.na(reaches$length_m) | reaches$length_m <= 0)) {
  stop("length_m must be positive for every reach.")
}

# -----------------------------------------------------------------------------
# Topologically order the directed network
# -----------------------------------------------------------------------------

remaining <- reaches$reach_id
processed <- character(0)
cumulative <- setNames(numeric(0), character(0))

while (length(remaining) > 0) {
  
  ready <- character(0)
  
  for (rid in remaining) {
    
    current <- reaches[match(rid, reaches$reach_id), ]
    
    upstream_ids <- reaches$reach_id[
      reaches$to_node == current$from_node
    ]
    
    if (all(upstream_ids %in% processed)) {
      ready <- c(ready, rid)
    }
  }
  
  if (length(ready) == 0) {
    stop(
      "Network cannot be ordered. Check line direction, node IDs, or cycles."
    )
  }
  
  for (rid in ready) {
    
    current <- reaches[match(rid, reaches$reach_id), ]
    
    upstream_ids <- reaches$reach_id[
      reaches$to_node == current$from_node
    ]
    
    upstream_arrival <- if (length(upstream_ids) == 0) {
      0
    } else {
      max(cumulative[upstream_ids])
    }
    
    cumulative[rid] <-
      upstream_arrival + current$travel_time_hr
    
    processed <- c(processed, rid)
  }
  
  remaining <- setdiff(remaining, ready)
}

reach_times <- reaches %>%
  mutate(
    cumulative_time_hr = as.numeric(cumulative[reach_id]),
    cumulative_time_hr_display = round(cumulative_time_hr)
  )

write_csv(
  reach_times,
  "data/reach_travel_times.csv"
)

# -----------------------------------------------------------------------------
# Create the hourly routed pulse state
# -----------------------------------------------------------------------------

display_times <- tibble(
  display_time = seq(
    event_start,
    display_end,
    by = "1 hour"
  )
)

pulse_state <- crossing(
  display_time = display_times$display_time,
  reach_id = reach_times$reach_id
) %>%
  left_join(
    reach_times,
    by = "reach_id"
  ) %>%
  mutate(
    source_time = display_time -
      hours(cumulative_time_hr_display),
    pulse_mm = event$effective_precipitation_mm[
      match(source_time, event$time)
    ],
    pulse_mm = replace_na(pulse_mm, 0)
  ) %>%
  select(
    display_time,
    reach_id,
    from_node,
    to_node,
    length_m,
    travel_time_hr,
    cumulative_time_hr,
    cumulative_time_hr_display,
    source_time,
    pulse_mm
  )

write_csv(
  pulse_state,
  "data/storm_pulse_state.csv"
)

write_lines(
  c(
    paste0(
      "effective_velocity_m_s = ",
      effective_velocity_m_s
    ),
    paste0(
      "alpha_hr_per_m = ",
      alpha_hr_per_m
    ),
    paste0(
      "maximum_cumulative_time_hr = ",
      max(reach_times$cumulative_time_hr)
    ),
    "Strahler order was not routed; it remains a static reach-layer attribute."
  ),
  "data/routing_velocity_summary.txt"
)

cat("Routing complete.\n")
cat("Effective precipitation table written.\n")
cat("Reach travel times written.\n")
cat("Storm pulse state written.\n")
