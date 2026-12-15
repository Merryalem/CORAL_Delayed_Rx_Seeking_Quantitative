# =====================================================================
# GEOSPATIAL ANALYSIS OF VISCERAL LEISHMANIASIS TREATMENT-SEEKING DELAY
# Study area: South Omo, Ari, and Konso Zones, Ethiopia
#
# Workflow:
#   1. Analysis settings and data preparation
#   2. Study area definition and mapping
#   3. Geographical cleaning and standardisation
#   4. Outcome harmonisation and prevalence estimation
#   5. Geocoding and geographical validation
#   6. Spatial autocorrelation 
#   7. Bernoulli spatial scan analysis
#   8. Export of analytical results
# =====================================================================


# =====================================================================
# 1. PACKAGES AND ANALYSIS SETTINGS
# =====================================================================

# Prepare packages.
packages <- c(
  "sf",
  "dplyr",
  "ggplot2",
  "stringr",
  "readr",
  "tibble",
  "spdep",
  "viridis",
  "scales",
  "cowplot",
  "stringdist"
)

# Prepare missing packages.
missing_packages <- setdiff(
  packages,
  rownames(installed.packages())
)

# Run this block only when its condition is satisfied.
if (length(missing_packages) > 0) {
  install.packages(
    missing_packages,
    repos = "https://cloud.r-project.org"
  )
}

# Load the required packages.
invisible(lapply(packages, library, character.only = TRUE))

# Set the random seed for reproducibility.
set.seed(123)


# ---------------------------------------------------------------------
# 1.1 Analysis parameters
# ---------------------------------------------------------------------

# Prepare project dir.
project_dir <- getwd()

# Set the spatial dir path.
spatial_dir <- file.path(
  project_dir,
  "CORAL Results",
  "Spatial analysis"
)

# Set the shape dir path.
shape_dir <- file.path(
  spatial_dir,
  "OCHA shape files",
  "OCHA",
  "eth_admin_boundaries.shp"
)

# Set the results dir path.
results_dir <- file.path(spatial_dir, "Results")
# Set the csv dir path.
csv_dir <- file.path(results_dir, "csv")
# Set the plots dir path.
plots_dir <- file.path(results_dir, "plots")
# Set the data dir path.
data_dir <- file.path(project_dir, "Dataset")

# Create the output directory if needed.
dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)
# Create the output directory if needed.
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

# Prepare selected region.
selected_region <- "South Ethiopia"
# Prepare selected zones.
selected_zones <- c("South Omo", "Ari", "Konso")

# Prepare projected crs.
projected_crs <- 32637
# Prepare geographic crs.
geographic_crs <- 4326

# Prepare delay threshold.
delay_threshold <- 30
# Prepare B.
B <- 9999L
# Prepare alpha.
alpha <- 0.05

# Prepare primary k.
primary_k <- 4L
# Prepare sensitivity k.
sensitivity_k <- c(3L, 6L)

# Prepare scan max km.
scan_max_km <- 50
# Prepare scan min patients.
scan_min_patients <- 5
# Prepare scan max population.
scan_max_population <- 0.50

# Prepare plot dpi.
plot_dpi <- 600
# Prepare display plots.
display_plots <- TRUE

# Patient-level exports must not be uploaded to a public repository.
export_patient_level <- FALSE


# Study-area subtitle shared by maps.
study_subtitle <- "South Omo, Ari, and Konso Zones, Ethiopia"

# ---------------------------------------------------------------------
# 1.3 Common plot theme and export functions
# ---------------------------------------------------------------------

# Prepare publication theme.
publication_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 15,
      margin = margin(b = 6)
    ),
    plot.subtitle = element_text(
      face = "bold",
      hjust = 0.5,
      size = 11,
      margin = margin(b = 12)
    ),
    plot.title.position = "plot",
    plot.caption = element_text(
      size = 9,
      hjust = 0
    ),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(
      face = "bold",
      colour = "black"
    ),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold"),
    legend.position = "right",
    strip.text = element_text(face = "bold"),
    plot.tag = element_text(face = "bold"),
    panel.grid = element_blank(),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    plot.margin = margin(12, 12, 12, 12)
  )

# Apply the common publication theme.
theme_set(publication_theme)

# Define the save plot helper function.
save_plot <- function(
    plot,
    filename,
    width = 12,
    height = 10
) {
  ggsave(
    filename = file.path(
      plots_dir,
      paste0(filename, ".png")
    ),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = plot_dpi,
    bg = "white"
  )
  
  if (display_plots) {
    print(plot)
  }
  
  invisible(plot)
}

# Define the save table helper function.
save_table <- function(data, filename) {
  if (inherits(data, "sf")) {
    data <- st_drop_geometry(data)
  }
  
  write_csv(
    data,
    file.path(csv_dir, paste0(filename, ".csv")),
    na = ""
  )
  
  invisible(data)
}

# Define the clean geo helper function.
clean_geo <- function(x) {
  na_if(
    str_to_lower(str_squish(as.character(x))),
    ""
  )
}

# Define the standardise name helper function.
standardise_name <- function(x) {
  x <- clean_geo(x)
  na_if(str_replace_all(x, "[^[:alnum:]]", ""), "")
}

# Define the matching summary helper function.
matching_summary <- function(data, status) {
  data %>%
    count(source, {{ status }}, name = "records") %>%
    group_by(source) %>%
    mutate(
      percentage = round(
        100 * records / sum(records),
        2
      )
    ) %>%
    ungroup()
}


# =====================================================================
# 2. DATA IMPORT AND GEOGRAPHICAL PREPARATION
# =====================================================================

# ---------------------------------------------------------------------
# 2.1 Administrative boundaries
# ---------------------------------------------------------------------

# Define the read boundary helper function.
read_boundary <- function(filename) {
  st_read(
    file.path(shape_dir, filename),
    quiet = TRUE
  ) %>%
    st_make_valid() %>%
    st_transform(projected_crs)
}

# Import the regions data.
regions <- read_boundary("eth_admin1.shp")
# Import the zones data.
zones <- read_boundary("eth_admin2.shp")
# Import the woredas data.
woredas <- read_boundary("eth_admin3.shp")


# ---------------------------------------------------------------------
# 2.2 Patient datasets
# ---------------------------------------------------------------------

# Import the patient data data.
patient_data <- read.csv(
  file.path(data_dir, "CORAL_clean_data.csv"),
  stringsAsFactors = FALSE
)

# Import the retro data data.
retro_data <- read.csv(
  file.path(data_dir, "retro_data.csv"),
  stringsAsFactors = FALSE
)

# Import the Prospect data data.
Prospect_data <- read.csv(
  file.path(data_dir, "prospect_data.csv"),
  stringsAsFactors = FALSE
)


# ---------------------------------------------------------------------
# 2.3 Harmonise geographical variables
# ---------------------------------------------------------------------

# Prepare geo patient.
geo_patient <- patient_data %>%
  transmute(
    patient_id = as.character(record_id),
    source = "patient_data",
    health_center = clean_geo(health_center),
    residence = clean_geo(residence),
    zone = NA_character_,
    woreda = NA_character_,
    kebele = clean_geo(kebele_village),
    village = clean_geo(village),
    duration_days = as.numeric(duration_days),
    fever_duration_days = NA_real_,
    delayed_care = as.integer(as.character(delayed_care))
  )

# Prepare geo retro.
geo_retro <- retro_data %>%
  transmute(
    patient_id = as.character(record_id_n),
    source = "retro_data",
    health_center = clean_geo(refer_hc),
    residence = NA_character_,
    zone = clean_geo(zone),
    woreda = clean_geo(woreda),
    kebele = clean_geo(kebele),
    village = NA_character_,
    duration_days = as.numeric(sick_days_bef),
    fever_duration_days = NA_real_,
    delayed_care = as.integer(
      duration_days >= delay_threshold
    )
  )

# Prepare geo prospect.
geo_prospect <- Prospect_data %>%
  transmute(
    patient_id = as.character(Record.ID.Meron),
    source = "Prospect_data",
    health_center = clean_geo(refer_hc),
    residence = NA_character_,
    zone = clean_geo(zone),
    woreda = clean_geo(woreda),
    kebele = clean_geo(kebele),
    village = NA_character_,
    duration_days = NA_real_,
    fever_duration_days = as.numeric(
      sx_fever_duration.days
    ),
    delayed_care = as.integer(
      fever_duration_days >= delay_threshold
    )
  )

# Prepare geo combined.
geo_combined <- bind_rows(
  geo_patient,
  geo_retro,
  geo_prospect
)

# Validate the required analysis conditions.
stopifnot(
  nrow(geo_combined) ==
    nrow(patient_data) +
    nrow(retro_data) +
    nrow(Prospect_data),
  all(
    is.na(geo_combined$delayed_care) |
      geo_combined$delayed_care %in% 0:1
  )
)

# Source-specific identifiers are not evidence of cross-dataset uniqueness.
duplicate_ids <- geo_combined %>%
  filter(!is.na(patient_id)) %>%
  count(source, patient_id) %>%
  filter(n > 1)

# Run this block only when its condition is satisfied.
if (nrow(duplicate_ids) > 0) {
  warning("Duplicate patient identifiers detected within data sources.")
}


# ---------------------------------------------------------------------
# 2.4 Geographical completeness
# ---------------------------------------------------------------------

# Prepare geo completeness.
geo_completeness <- geo_combined %>%
  group_by(source) %>%
  summarise(
    total_records = n(),
    available_zone = sum(!is.na(zone)),
    available_woreda = sum(!is.na(woreda)),
    available_kebele = sum(!is.na(kebele)),
    available_village = sum(!is.na(village)),
    available_health_center = sum(!is.na(health_center)),
    missing_kebele = sum(is.na(kebele)),
    unique_kebeles = n_distinct(kebele, na.rm = TRUE),
    unique_villages = n_distinct(village, na.rm = TRUE),
    kebele_completeness = round(
      100 * available_kebele / total_records,
      2
    ),
    .groups = "drop"
  )

# Prepare geo locations.
geo_locations <- geo_combined %>%
  count(
    source,
    zone,
    woreda,
    kebele,
    village,
    health_center,
    sort = TRUE
  )

# Display the result for inspection.
print(geo_completeness)

# Export the table to the CSV results directory.
save_table(geo_completeness, "geographical_completeness")
# Export the table to the CSV results directory.
save_table(geo_locations, "geo_locations")


# =====================================================================
# 3. STUDY AREA DEFINITION AND MAPPING
# =====================================================================

# ---------------------------------------------------------------------
# 3.1 Extract the study region, zones, and woredas
# ---------------------------------------------------------------------

# Prepare south ethiopia.
south_ethiopia <- regions %>%
  filter(adm1_name == selected_region)

# Validate the required analysis conditions.
stopifnot(nrow(south_ethiopia) > 0)

# Run this block only when its condition is satisfied.
if ("adm1_name" %in% names(zones)) {
  
  south_ethiopia_zones <- zones %>%
    filter(adm1_name == selected_region)
  
} else {
  
  zone_points <- st_point_on_surface(zones)
  
  inside_region <- lengths(
    st_within(
      zone_points,
      st_union(south_ethiopia)
    )
  ) > 0
  
  south_ethiopia_zones <- zones[inside_region, ]
}

# Prepare study zones.
study_zones <- south_ethiopia_zones %>%
  filter(adm2_name %in% selected_zones)

# Prepare study woredas.
study_woredas <- woredas %>%
  filter(adm2_name %in% selected_zones)

# Run this block only when its condition is satisfied.
if ("adm1_name" %in% names(study_woredas)) {
  study_woredas <- study_woredas %>%
    filter(adm1_name == selected_region)
}

# Validate the required analysis conditions.
stopifnot(
  all(selected_zones %in% study_zones$adm2_name),
  all(selected_zones %in% study_woredas$adm2_name),
  !anyNA(study_woredas$adm3_pcode)
)

# Dissolve multipart features into unique administrative units.
woreda_polygons <- study_woredas %>%
  group_by(
    adm2_name,
    adm3_name,
    adm2_pcode,
    adm3_pcode
  ) %>%
  summarise(.groups = "drop")

# Validate the required analysis conditions.
stopifnot(!anyDuplicated(woreda_polygons$adm3_pcode))

# Prepare woreda reference.
woreda_reference <- woreda_polygons %>%
  st_drop_geometry() %>%
  arrange(adm2_name, adm3_name)

# Prepare woreda counts.
woreda_counts <- woreda_reference %>%
  count(adm2_name, name = "number_of_woredas")

# Export the table to the CSV results directory.
save_table(woreda_reference, "study_woreda_reference")
# Export the table to the CSV results directory.
save_table(woreda_counts, "study_woreda_counts")


# ---------------------------------------------------------------------
# 3.2 National administrative map
# ---------------------------------------------------------------------

# Construct the map ethiopia figure.
map_ethiopia <- ggplot() +
  geom_sf(
    data = regions,
    aes(fill = adm1_name),
    colour = "white",
    linewidth = 0.3
  ) +
  geom_sf(
    data = south_ethiopia,
    fill = NA,
    colour = "black",
    linewidth = 1.2
  ) +
  scale_fill_manual(values = local({
    region_names <- sort(unique(regions$adm1_name))
    region_colours <- setNames(scales::hue_pal()(length(region_names)), region_names)
    if ("Contested" %in% region_names) {
      region_colours["Contested"] <- "grey75"
    }
    region_colours
  })) +
  labs(
    title = "Administrative Regions of Ethiopia",
    subtitle = "South Ethiopia Region highlighted",
    fill = "Region",
    x = "Longitude",
    y = "Latitude"
  )

# Construct the map ethiopia labelled figure.
map_ethiopia_labelled <- map_ethiopia +
  geom_sf_text(
    data = regions,
    aes(label = adm1_name),
    size = 2.5,
    fontface = "bold"
  ) +
  theme(legend.position = "none")


map_ethiopia
# ---------------------------------------------------------------------
# 3.3 Administrative zones of South Ethiopia
# ---------------------------------------------------------------------

# Construct the map south ethiopia figure.
map_south_ethiopia <- ggplot() +
  geom_sf(
    data = south_ethiopia_zones,
    aes(fill = adm2_name),
    colour = "white",
    linewidth = 0.5
  ) +
  geom_sf_text(
    data = south_ethiopia_zones,
    aes(label = adm2_name),
    size = 3,
    fontface = "bold"
  ) +
  labs(
    title = "Administrative Zones of South Ethiopia",
    subtitle = "Geographical context of the VL study",
    fill = "Zone",
    x = "Longitude",
    y = "Latitude"
  )


map_south_ethiopia
# ---------------------------------------------------------------------
# 3.4 Selected study zones
# ---------------------------------------------------------------------

# Construct the map study context figure.
map_study_context <- ggplot() +
  geom_sf(
    data = south_ethiopia_zones,
    fill = "grey90",
    colour = "white"
  ) +
  geom_sf(
    data = study_zones,
    aes(fill = adm2_name),
    colour = "black",
    linewidth = 0.5
  ) +
  geom_sf_text(
    data = study_zones,
    aes(label = adm2_name),
    size = 4,
    fontface = "bold"
  ) +
  scale_fill_manual(values = c(
    "South Omo" = "#66C2A5",
    "Ari" = "red2",
    "Konso" = "yellow3"
  )) +
  labs(
    title = "Location of the Selected Study Zones",
    subtitle = "South Ethiopia Region",
    fill = "Study zone",
    x = "Longitude",
    y = "Latitude"
  )

map_study_context

# Construct the map study zones figure.
map_study_zones <- ggplot(study_zones) +
  geom_sf(
    aes(fill = adm2_name),
    colour = "black",
    linewidth = 0.5
  ) +
  geom_sf_text(
    aes(label = adm2_name),
    size = 4,
    fontface = "bold"
  ) +
  scale_fill_manual(values = c(
    "South Omo" = "#66C2A5",
    "Ari" = "red2",
    "Konso" = "yellow3"
  )) +
  labs(
    title = "Geographical Study Area",
    subtitle = study_subtitle,
    x = "Longitude",
    y = "Latitude"
  ) +
  theme(legend.position = "none")

map_study_zones
# ---------------------------------------------------------------------
# 3.5 Woreda-level study area map
# ---------------------------------------------------------------------

# Construct the map study woredas figure.
map_study_woredas <- ggplot() +
  geom_sf(
    data = woreda_polygons,
    aes(fill = interaction(adm2_name, adm3_name)),
    colour = "grey40",
    linewidth = 0.3
  ) +
  geom_sf(
    data = study_zones,
    fill = NA,
    colour = "black",
    linewidth = 1
  ) +
  geom_sf_text(
    data = woreda_polygons,
    aes(label = adm3_name),
    size = 2.8,
    fontface = "bold"
  ) +
  labs(
    title = "Administrative Woredas of the Study Area",
    subtitle = study_subtitle,
    x = "Longitude",
    y = "Latitude"
  ) +
  theme(legend.position = "none")

map_study_woredas

# ---------------------------------------------------------------------
# 3.6 Combined study area figure
# ---------------------------------------------------------------------

# Prepare panel theme.
panel_theme <- theme(
  legend.position = "none",
  plot.title = element_text(size = 12),
  plot.subtitle = element_text(size = 9),
  axis.title = element_blank()
)

# Construct the combined study map figure.
combined_study_map <- ggdraw() +
  draw_plot(
    map_ethiopia_labelled + panel_theme,
    x = 0,
    y = 0.52,
    width = 0.46,
    height = 0.48
  ) +
  draw_plot(
    map_south_ethiopia + panel_theme,
    x = 0.54,
    y = 0.52,
    width = 0.46,
    height = 0.48
  ) +
  draw_plot(
    map_study_context + panel_theme,
    x = 0.25,
    y = 0,
    width = 0.50,
    height = 0.46
  ) +
  draw_grob(
    grid::segmentsGrob(
      x0 = 0.46,
      x1 = 0.54,
      y0 = 0.76,
      y1 = 0.76,
      arrow = grid::arrow(
        length = grid::unit(0.25, "cm"),
        type = "closed"
      ),
      gp = grid::gpar(col = "black", lwd = 2)
    )
  ) +
  draw_grob(
    grid::segmentsGrob(
      x0 = 0.77,
      x1 = 0.65,
      y0 = 0.52,
      y1 = 0.46,
      arrow = grid::arrow(
        length = grid::unit(0.25, "cm"),
        type = "closed"
      ),
      gp = grid::gpar(col = "black", lwd = 2)
    )
  ) +
  draw_plot_label(
    label = c("A", "B", "C"),
    x = c(0.01, 0.55, 0.26),
    y = c(0.99, 0.99, 0.45),
    size = 16,
    fontface = "bold"
  )

# Construct the combined study map figure.
combined_study_map <- plot_grid(
  ggdraw() +
    draw_label(
      "Geographical Location of the Study Area",
      x = 0.5,
      fontface = "bold",
      size = 16
    ),
  ggdraw() +
    draw_label(
      "Visceral leishmaniasis treatment-seeking delay study",
      x = 0.5,
      fontface = "bold",
      size = 11
    ),
  combined_study_map,
  ncol = 1,
  rel_heights = c(0.05, 0.04, 0.91)
)

# Save and display the figure.
save_plot(map_ethiopia, "ethiopia_administrative_regions")
# Save and display the figure.
save_plot(map_ethiopia_labelled, "ethiopia_labelled")
# Save and display the figure.
save_plot(map_south_ethiopia, "south_ethiopia_zones")
# Save and display the figure.
save_plot(map_study_context, "study_zones_context")
# Save and display the figure.
save_plot(map_study_zones, "study_zones")

# Save and display the figure.
save_plot(
  combined_study_map,
  "Figure_1_Combined_Study_Area_Map",
  width = 16,
  height = 12
)

# Save and display the figure.
save_plot(
  map_study_woredas,
  "Figure_2_Study_Woreda_Map",
  width = 12,
  height = 12
)


# =====================================================================
# 4. GEOGRAPHICAL CLEANING AND STANDARDISATION
# =====================================================================

# ---------------------------------------------------------------------
# 4.1 Official administrative reference
# ---------------------------------------------------------------------

# Prepare geo reference.
geo_reference <- woreda_reference %>%
  rename(
    official_zone = adm2_name,
    official_woreda = adm3_name
  ) %>%
  mutate(
    zone_key = standardise_name(official_zone),
    woreda_key = standardise_name(official_woreda)
  )

# Validate the required analysis conditions.
stopifnot(
  !anyDuplicated(
    geo_reference[c("zone_key", "woreda_key")]
  )
)

# Prepare geo cleaned.
geo_cleaned <- geo_combined %>%
  mutate(
    zone_original = zone,
    woreda_original = woreda,
    zone_key = standardise_name(zone),
    woreda_key = standardise_name(woreda)
  ) %>%
  left_join(
    geo_reference,
    by = c("zone_key", "woreda_key"),
    na_matches = "never",
    relationship = "many-to-one"
  ) %>%
  mutate(
    match_status = case_when(
      !is.na(official_woreda) ~ "Matched",
      is.na(zone_key) & is.na(woreda_key) ~
        "Missing zone and woreda",
      is.na(zone_key) ~ "Missing zone",
      is.na(woreda_key) ~ "Missing woreda",
      !zone_key %in% geo_reference$zone_key ~
        "Zone not in study reference",
      TRUE ~ "Unmatched woreda"
    )
  )

# Prepare initial matching summary.
initial_matching_summary <- matching_summary(
  geo_cleaned,
  match_status
)

# Prepare unmatched woredas.
unmatched_woredas <- geo_cleaned %>%
  filter(match_status != "Matched") %>%
  count(
    source,
    zone_original,
    woreda_original,
    match_status,
    name = "records",
    sort = TRUE
  )

# Export the table to the CSV results directory.
save_table(
  initial_matching_summary,
  "initial_geographical_matching"
)

# Export the table to the CSV results directory.
save_table(unmatched_woredas, "unmatched_woredas")


# ---------------------------------------------------------------------
# 4.2 Correct recorded woreda spelling variations
# ---------------------------------------------------------------------

# Prepare woreda corrections.
woreda_corrections <- tribble(
  ~zone,       ~recorded,       ~corrected,
  "South Omo", "nyangatom",     "Nyngatom",
  "South Omo", "gnangatom",     "Nyngatom",
  "South Omo", "nyangatome",    "Nyngatom",
  "South Omo", "malle",         "Malie",
  "South Omo", "salamgo",       "Salamago",
  "South Omo", "hamere",        "Hamer",
  "South Omo", "dasenech",      "Dasenech /Kuraz",
  "South Omo", "dassnch",       "Dasenech /Kuraz",
  "South Omo", "benatsemaye",   "Bena Tsemay",
  "South Omo", "bena themay",   "Bena Tsemay",
  "Ari",       "bakadawla",     "Baka Dawula",
  "Ari",       "wuba ari",      "Wub Ari",
  "Ari",       "semen ari",     "North Ari",
  "Konso",     "karate zuria",  "Karat Zuria",
  "Konso",     "kolem",         "Kolme",
  "Konso",     "koleme",        "Kolme"
) %>%
  transmute(
    zone_key = standardise_name(zone),
    woreda_key = standardise_name(recorded),
    corrected_woreda = corrected
  )

# Prepare geo corrected.
geo_corrected <- geo_cleaned %>%
  left_join(
    woreda_corrections,
    by = c("zone_key", "woreda_key"),
    na_matches = "never",
    relationship = "many-to-one"
  ) %>%
  mutate(
    woreda_key_updated = coalesce(
      standardise_name(corrected_woreda),
      woreda_key
    )
  ) %>%
  select(
    -official_zone,
    -official_woreda,
    -adm2_pcode,
    -adm3_pcode
  ) %>%
  left_join(
    geo_reference,
    by = c(
      "zone_key",
      "woreda_key_updated" = "woreda_key"
    ),
    na_matches = "never",
    relationship = "many-to-one"
  ) %>%
  mutate(
    match_status_updated = case_when(
      !is.na(official_woreda) &
        match_status == "Matched" ~
        "Originally matched",
      !is.na(official_woreda) ~
        "Matched after correction",
      TRUE ~ match_status
    )
  )

# Prepare updated matching summary.
updated_matching_summary <- matching_summary(
  geo_corrected,
  match_status_updated
)

# Prepare remaining unmatched.
remaining_unmatched <- geo_corrected %>%
  filter(is.na(official_woreda)) %>%
  count(
    source,
    zone_original,
    woreda_original,
    name = "records",
    sort = TRUE
  )

# Export the table to the CSV results directory.
save_table(
  updated_matching_summary,
  "matching_after_spelling_correction"
)

# Export the table to the CSV results directory.
save_table(
  remaining_unmatched,
  "unmatched_after_spelling_correction"
)


# ---------------------------------------------------------------------
# 4.3 Assign woredas using health centre catchment information
# ---------------------------------------------------------------------

# Catchment assignments are proxies for patient residence.

# Prepare hc reference.
hc_reference <- tribble(
  ~health_center, ~assigned_woreda,
  "alduba hc",    "Bena Tsemay",
  "assile hc",    "Hamer",
  "kangatin hc",  "Nyngatom",
  "turmi hc",     "Turmi town"
)

# Prepare geo hc corrected.
geo_hc_corrected <- geo_corrected %>%
  left_join(
    hc_reference,
    by = "health_center",
    relationship = "many-to-one"
  ) %>%
  mutate(
    hc_assigned =
      source == "patient_data" &
      is.na(official_woreda) &
      !is.na(assigned_woreda),
    
    official_zone = if_else(
      hc_assigned,
      "South Omo",
      official_zone
    ),
    
    official_woreda = if_else(
      hc_assigned,
      assigned_woreda,
      official_woreda
    ),
    
    location_assignment_method = case_when(
      hc_assigned ~ "Health centre catchment",
      match_status_updated == "Originally matched" ~
        "Recorded location",
      match_status_updated == "Matched after correction" ~
        "Spelling correction",
      TRUE ~ "Unresolved"
    ),
    
    match_status_final = case_when(
      hc_assigned ~ "Matched using health centre",
      TRUE ~ match_status_updated
    )
  )

# Export the table to the CSV results directory.
save_table(
  matching_summary(
    geo_hc_corrected,
    match_status_final
  ),
  "matching_after_health_centre_assignment"
)


# ---------------------------------------------------------------------
# 4.4 Manual geographical corrections and exclusions
# ---------------------------------------------------------------------

# Prepare manual corrections.
manual_corrections <- tribble(
  ~zone_original, ~woreda_original, ~new_zone, ~new_woreda,
  "konso", "konso",    "Konso", "Karat town",
  "konso", "segen",    "Konso", "Segen Zuria",
  "konso", "abaroba",  "Konso", "Karat town",
  "konso", "unknown",  "Konso", "Karat town",
  "konso", "ale",      "Konso", "Karat town",
  "konso", "fasha",    "Konso", "Karat town",
  "konso", "kolmele",  "Konso", "Karat town",
  "konso", "darogawe", "Konso", "Karat town",
  "konso", "doha",     "Konso", "Karat town",
  "konso", "kaho",     "Konso", "Karat town",
  "konso", "karat",    "Konso", "Karat town",
  "konso", "taragame", "Konso", "Karat town",
  "south omo", "demeka", "South Omo", "Hamer",
  "south omo", "turmi", "South Omo", "Turmi town",
  "ari", "salamago", "South Omo", "Salamago",
  "salamgo", "hana", "South Omo", "Salamago",
  "south", "gnangatom", "South Omo", "Nyngatom",
  "south omo", "kangaten", "South Omo", "Nyngatom"
)

# Prepare exclusion reference.
exclusion_reference <- tribble(
  ~zone_original, ~woreda_original, ~exclusion_reason,
  NA_character_, NA_character_, "Missing geographical information",
  "borena", "teltele", "Outside study area",
  "ale", "welango", "Outside study area",
  "basketo", "basketoliworeda", "Outside study area",
  "gardula", "gidole", "Outside study area",
  "yabelo", "teletele", "Outside study area",
  "oromia", "guji", "Outside study area"
)

# Prepare geo master final.
geo_master_final <- geo_hc_corrected %>%
  mutate(
    previously_unmatched = is.na(official_woreda)
  ) %>%
  left_join(
    manual_corrections,
    by = c("zone_original", "woreda_original"),
    relationship = "many-to-one"
  ) %>%
  left_join(
    exclusion_reference,
    by = c("zone_original", "woreda_original"),
    na_matches = "na",
    relationship = "many-to-one"
  ) %>%
  mutate(
    manually_corrected =
      previously_unmatched & !is.na(new_woreda),
    
    excluded_from_spatial =
      previously_unmatched & !is.na(exclusion_reason),
    
    official_zone = if_else(
      manually_corrected,
      new_zone,
      official_zone
    ),
    
    official_woreda = if_else(
      manually_corrected,
      new_woreda,
      official_woreda
    ),
    
    exclusion_reason = if_else(
      excluded_from_spatial,
      exclusion_reason,
      NA_character_
    ),
    
    location_assignment_method = case_when(
      manually_corrected ~ "Manual geographical correction",
      excluded_from_spatial ~ "Excluded",
      TRUE ~ location_assignment_method
    ),
    
    match_status_final = case_when(
      manually_corrected ~ "Matched after manual correction",
      excluded_from_spatial ~ "Excluded",
      TRUE ~ match_status_final
    )
  ) %>%
  select(
    -adm2_pcode,
    -adm3_pcode,
    -new_zone,
    -new_woreda
  ) %>%
  left_join(
    geo_reference %>%
      select(
        official_zone,
        official_woreda,
        adm2_pcode,
        adm3_pcode
      ),
    by = c("official_zone", "official_woreda"),
    na_matches = "never",
    relationship = "many-to-one"
  )

# Validate the required analysis conditions.
stopifnot(nrow(geo_master_final) == nrow(geo_combined))

# Prepare correction log.
correction_log <- geo_master_final %>%
  filter(manually_corrected) %>%
  count(
    source,
    zone_original,
    woreda_original,
    official_zone,
    official_woreda,
    name = "records"
  )

# Prepare exclusion log.
exclusion_log <- geo_master_final %>%
  filter(excluded_from_spatial) %>%
  count(
    source,
    zone_original,
    woreda_original,
    exclusion_reason,
    name = "records"
  )

# Prepare remaining unresolved.
remaining_unresolved <- geo_master_final %>%
  filter(
    !excluded_from_spatial,
    is.na(adm3_pcode)
  ) %>%
  count(
    source,
    zone_original,
    woreda_original,
    official_zone,
    official_woreda,
    name = "records"
  )

# Prepare geo spatial final.
geo_spatial_final <- geo_master_final %>%
  filter(
    !excluded_from_spatial,
    !is.na(adm3_pcode)
  )

# Prepare final summary.
final_summary <- geo_master_final %>%
  summarise(
    original_records = n(),
    previously_matched = sum(!previously_unmatched),
    manual_corrections = sum(manually_corrected),
    excluded_records = sum(excluded_from_spatial),
    remaining_unresolved = sum(
      !excluded_from_spatial & is.na(adm3_pcode)
    ),
    final_spatial_records = sum(
      !excluded_from_spatial & !is.na(adm3_pcode)
    )
  )

# Validate the required analysis conditions.
stopifnot(
  final_summary$original_records ==
    final_summary$excluded_records +
    final_summary$remaining_unresolved +
    final_summary$final_spatial_records
)

# Display the result for inspection.
print(final_summary)

# Export the table to the CSV results directory.
save_table(final_summary, "geographical_cleaning_summary")
# Export the table to the CSV results directory.
save_table(correction_log, "geographical_correction_log")
# Export the table to the CSV results directory.
save_table(exclusion_log, "geographical_exclusion_log")
# Export the table to the CSV results directory.
save_table(remaining_unresolved, "remaining_unresolved_locations")

# Export the table to the CSV results directory.
save_table(
  matching_summary(geo_master_final, match_status_final),
  "final_geographical_matching"
)

# Run this block only when its condition is satisfied.
if (export_patient_level) {
  save_table(geo_master_final, "geo_master_final")
}

# =====================================================================
# 5. OUTCOME HARMONISATION AND WOREDA PREVALENCE
# =====================================================================

# Summarise outcome completeness and delay status by data source.
outcome_summary <- geo_spatial_final %>%
  group_by(source) %>%
  summarise(
    total_patients = n(),
    missing_outcomes = sum(is.na(delayed_care)),
    valid_outcomes = sum(!is.na(delayed_care)),
    delayed_patients = sum(delayed_care == 1, na.rm = TRUE),
    non_delayed_patients = sum(delayed_care == 0, na.rm = TRUE),
    .groups = "drop"
  )

# Display the outcome completeness summary.
outcome_summary

# Export the outcome completeness summary.
save_table(outcome_summary, "outcome_harmonisation_summary")

# Exclude patients with missing treatment-seeking delay status.
geo_spatial_final <- geo_spatial_final %>%
  filter(!is.na(delayed_care))

# Verify that all remaining patients have a valid binary outcome.
stopifnot(
  !anyNA(geo_spatial_final$delayed_care),
  all(geo_spatial_final$delayed_care %in% c(0, 1))
)

# Display the final analytical sample size.
nrow(geo_spatial_final)

# Display the distribution of treatment-seeking delay status.
table(geo_spatial_final$delayed_care)

# Calculate treatment-seeking delay prevalence by woreda.
woreda_prevalence <- geo_spatial_final %>%
  group_by(
    adm3_pcode,
    official_zone,
    official_woreda
  ) %>%
  summarise(
    total_patients = n(),
    
    valid_patients = sum(!is.na(delayed_care)),
    
    delayed_patients = sum(
      delayed_care == 1,
      na.rm = TRUE
    ),
    
    prevalence = if_else(
      valid_patients > 0,
      100 * delayed_patients / valid_patients,
      NA_real_
    ),
    
    .groups = "drop"
  )

# Join woreda-level prevalence estimates to administrative boundaries.
woreda_spatial <- woreda_polygons %>%
  left_join(
    woreda_prevalence,
    by = "adm3_pcode",
    relationship = "one-to-one"
  )

# Export woreda-level prevalence estimates to the CSV results directory.
save_table(woreda_prevalence, "woreda_prevalence")


# ---------------------------------------------------------------------
# 5.1 Woreda prevalence map
# ---------------------------------------------------------------------

# Construct the woreda-level treatment-seeking delay prevalence map.
map_prevalence <- ggplot(woreda_spatial) +
  geom_sf(
    aes(fill = prevalence),
    colour = "grey40",
    linewidth = 0.4
  ) +
  geom_sf_label(
    aes(
      label = if_else(
        is.na(prevalence),
        paste0(adm3_name, "\nNo data"),
        paste0(
          adm3_name,
          "\n",
          sprintf("%.2f%%", prevalence)
        )
      )
    ),
    size = 2.5,
    fontface = "bold",
    fill = scales::alpha("white", 0.80),
    colour = "black",
    label.padding = grid::unit(0.12, "lines")
  ) +
  scale_fill_viridis_c(
    option = "plasma",
    direction = 1,
    limits = c(0, 100),
    na.value = "grey85",
    labels = scales::label_number(suffix = "%")
  ) +
  labs(
    title = "Prevalence of Delayed Treatment Seeking Among VL Patients",
    subtitle = study_subtitle,
    fill = "Delay (%)",
    x = "Longitude",
    y = "Latitude",
    caption = paste0(
      "Delay threshold: at least ", delay_threshold, " days. ",
      "Estimates are pooled across 2022-2026 \n and include patients ",
      "recorded during the 2023 VL outbreak year."
    )
  )

map_prevalence

# Save and display the prevalence map.
save_plot(
  map_prevalence,
  "Figure_3_Woreda_Delay_Prevalence"
)


# =====================================================================
# 6. GEOCODING AND GEOGRAPHICAL VALIDATION
# =====================================================================

# ---------------------------------------------------------------------
# 6.1 Standardise kebele names
# ---------------------------------------------------------------------

# Define the standardise location helper function.
standardise_location <- function(x) {
  
  x <- clean_geo(x)
  
  case_when(
    x %in% c(
      "kangaten", "kangatin", "kangatene",
      "narogoy", "nyangatom"
    ) ~ "kangaten",
    
    x %in% c(
      "bangoza", "bongozo", "bongoza"
    ) ~ "bongozo",
    
    x %in% c("kela", "kella") ~ "kela",
    
    x %in% c(
      "angude", "angoda", "angode", "argude"
    ) ~ "angude",
    
    x %in% c(
      "asile", "asele", "assile", "assille"
    ) ~ "assile",
    
    x %in% c(
      "gongode", "gongoda", "gonegode"
    ) ~ "gongode",
    
    x %in% c(
      "erbo", "erbore", "arbore"
    ) ~ "erbore",
    
    x %in% c(
      "turmi", "turime", "turme", "turmi town"
    ) ~ "turmi",
    
    x %in% c("besheda", "beshada") ~ "besheda",
    
    x %in% c(
      "omorate", "omoreta", "omorte", "omorate town"
    ) ~ "omorate",
    
    x %in% c("abaroba", "arbaroba") ~ "abaroba",
    
    x %in% c("maki", "makie") ~ "maki",
    
    x %in% c(
      "kola keja", "kolakeja", "kola keji"
    ) ~ "kolakeja",
    
    x %in% c(
      "kajamaken", "kajamakin"
    ) ~ "kajamakin",
    
    x %in% c(
      "shenkora", "shonkora"
    ) ~ "shenkora",
    
    x %in% c(
      "chare", "charie koorie", "kopriay",
      "kopereya", "kore kopereya",
      "core coperia", "core koperea"
    ) ~ "kopereya",
    
    x %in% c(
      "lorekachwe", "lorengkachew",
      "loreniccshw", "loronkach",
      "lorenkachawe"
    ) ~ "lorenkachawe",
    
    x %in% c(
      "minogalty", "minogelte",
      "minogilti", "mingoleti"
    ) ~ "minogelte",
    
    x %in% c(
      "mrsha", "mrsha kuluma",
      "m/kuloma", "mrsha_kuluma"
    ) ~ "mrsha_kuluma",
    
    x %in% c("dimeka", "demeka") ~ "dimeka",
    
    x %in% c(
      "dega keja alla", "dekakeja", "dega kejo"
    ) ~ "dekakeja",
    
    x %in% c("kolme", "koleme") ~ "kolme",
    
    x %in% c(
      "b/tsemay", "bena tsemay", "bena_tsemay"
    ) ~ "bena_tsemay",
    
    x %in% c("lokorlem", "lokorleme") ~ "lokorleme",
    
    x %in% c("lokamegnan", "lokomge") ~ "lokomge",
    
    x %in% c("ayepa", "aypa") ~ "ayepa",
    
    x %in% c("lapakor", "lopakor") ~ "lopakor",
    
    x %in% c("goldiya", "golediya") ~ "golediya",
    
    x %in% c("luka", "sheleluka") ~ "luka",
    
    x %in% c("karate", "karat town") ~ "karate",
    
    x %in% c(
      "hana", "yadota town", "selamago", "salamago"
    ) ~ "hana",
    
    TRUE ~ x
  )
}

# Prepare geo geocoding.
geo_geocoding <- geo_spatial_final %>%
  mutate(
    geocoding_id = row_number(),
    
    kebele_clean = case_when(
      official_woreda == "Nyngatom" &
        kebele %in% c("lebere", "leberre") ~ "lebere",
      
      official_woreda == "Salamago" &
        kebele %in% c(
          "doromayizo", "doromoyzo"
        ) ~ "doromayizo",
      
      official_woreda == "Salamago" &
        kebele %in% c(
          "sesema", "tsesema"
        ) ~ "sesema",
      
      TRUE ~ kebele
    ),
    
    kebele_standardised = standardise_location(kebele_clean),
    
    kebele_key = kebele_standardised,
    
    geocoding_level = if_else(
      is.na(kebele_key),
      "Woreda",
      "Kebele"
    ),
    
    geocoding_location = coalesce(
      kebele_key,
      official_woreda
    )
  )

# Prepare geocoding lookup.
geocoding_lookup <- geo_geocoding %>%
  count(
    adm3_pcode,
    official_woreda,
    geocoding_location,
    geocoding_level,
    name = "total_patients"
  ) %>%
  arrange(official_woreda, geocoding_location)

# Prepare kebele correction log.
kebele_correction_log <- geo_geocoding %>%
  filter(
    !is.na(kebele),
    kebele != kebele_standardised
  ) %>%
  count(
    official_woreda,
    kebele,
    kebele_standardised,
    name = "records"
  )

# Export the table to the CSV results directory.
save_table(geocoding_lookup, "geocoding_location_lookup")
# Export the table to the CSV results directory.
save_table(kebele_correction_log, "kebele_correction_log")


# ---------------------------------------------------------------------
# 6.2 Manual GPS reference dictionary
# ---------------------------------------------------------------------

# Reference coordinates represent geographical locations identified
# through manual map searches, not individual patient households.
# Kakuta references were added from the sources noted in the
# original workflow: WHO surveillance reports and OpenStreetMap.

# Prepare gps reference.
gps_reference <- read.table(
  text = "
location latitude longitude
angude 4.954583 36.491178
assile 4.830296 36.765322
assile 4.841828 36.731499
gongode 5.759666 36.882076
gongode 5.763135 36.887148
gongode 5.762921 36.884658
kangaten 5.198215 36.096030
kangaten 5.190313 36.068644
kangaten 5.223565 36.066638
kangaten 5.210291 36.106164
kangaten 5.220971 36.088240
kangaten 5.201747 36.066178
kangaten 5.188778 36.067404
kangaten 5.205480 36.059145
lorengkachew 5.241879 36.110209
aypa 5.184651 36.156021
kardes 5.181018 36.210352
kuchuru 5.306163 36.146118
kuchuru 5.310435 36.268186
kuchuru 5.355938 36.105736
kuchuru 5.348900 36.104073
besheda 5.126907 36.400593
omorate 4.793506 36.052097
lopakor 5.286570 36.005804
lopakor 5.262676 36.011789
golediya 5.680371 36.514320
alduba 5.362049 36.639195
alduba 5.427292 36.645665
alduba 5.397558 36.637864
alduba 5.382781 36.631432
alduba 5.359629 36.631432
hamer 5.160298 36.688721
dimeka 5.177679 36.541577
karate 5.397484 37.479947
kolakeja 5.039469 36.305445
kolakeja 5.038569 36.243649
kolakeja 5.037941 36.349530
kako 5.657733 36.656797
keyafer 5.525037 36.732720
luka 5.460096 36.841436
turmi 4.972065 36.478556
turmi 4.977568 36.490263
turmi 4.978939 36.480816
turmi 4.975891 36.491290
turmi 4.981016 36.483578
turmi 4.981313 36.484697
erbo 5.005611 36.836026
erbo 5.041211 36.831668
erbo 5.029321 36.821136
erbo 5.043919 36.812055
minogelte 4.708736 36.603642
minogelte 4.600395 36.629082
hana 6.228402 36.126866
hana 6.232682 36.119625
hana 6.228946 36.140615
hana 6.218219 36.122309
hana 6.220568 36.119061
hana 6.220167 36.143836
hana 6.215444 36.142735
hana 6.310221 36.134711
hana 6.296900 36.073828
hana 6.241710 36.213208
abaroba 5.267551 37.248028
abaroba 5.266291 37.248114
abaroba 5.268043 37.247524
mrsha_kuluma 4.910650 36.264603
mrsha_kuluma 4.873693 36.301696
mrsha_kuluma 4.817329 36.323951
maji 6.046176 35.580548
shenkora 5.036566 36.016425
shenkora 5.066793 36.127570
shenkora 5.071855 36.087699
shenkora 5.050051 36.098644
chare 5.277839 36.056149
chare 5.277296 36.050007
chare 5.277942 36.048756
chare 5.277120 36.048179
dekakeja 5.010053 36.638153
bena_tsemay 5.223357 36.938229
bura 5.136858 36.924200
buso 5.316468 37.420243
buso 5.315013 37.421949
buso 5.313661 37.418931
jarso 5.331033 37.462854
jarso 5.307267 37.487135
jarso 5.281450 37.502773
kolme 5.319238 37.256004
kolme 5.319712 37.257618
segen 5.618159 37.599574
doha 5.279559 37.300711
doha 5.251876 37.293823
doha 5.276102 37.287457
napatokoyet 5.144660 36.088481
kajamakin 5.096616 35.985367
kajamakin 5.136717 35.981053
kajamakin 5.080861 35.953733
kajamakin 5.095661 35.929767
lokorleme 5.364657 35.899812
lokomge 5.273259 35.884440
borkonech 4.852372 36.029689
bongozo 5.370428 36.074967
bongozo 5.390560 36.074985
bongozo 5.383274 36.058883
bongozo 5.395037 36.065888
bongozo 5.398368 36.092551
bongozo 5.395973 36.070175
bongozo 5.402427 36.108757
bongozo 5.381608 36.126218
bongozo 5.392434 36.047904
bongozo 5.418041 36.068398
bongozo 5.413877 36.039435
bongozo 5.522773 36.055422
aomohena 6.211716 36.104810
maki 6.004205 36.319887
maki 5.955668 36.289250
maki 5.933825 36.369500
maki 5.970230 36.388482
maki 5.987218 36.340764
kela 6.088836 37.039967
kakuta 5.374840 35.777480
kakuta 5.373800 35.768783
kakuta 5.386500 35.765767
kakuta 5.374750 35.766850
kakuta 5.376983 35.768783
kakuta 5.379417 35.768833
kakuta 5.389650 35.770433
",
  header = TRUE,
  stringsAsFactors = FALSE
) %>%
  as_tibble() %>%
  distinct() %>%
  mutate(
    reference_id = row_number(),
    location_original = location,
    location = standardise_location(location),
    kebele_key = location
  )

# Validate the required analysis conditions.
stopifnot(
  all(is.finite(gps_reference$latitude)),
  all(is.finite(gps_reference$longitude)),
  all(abs(gps_reference$latitude) <= 90),
  all(abs(gps_reference$longitude) <= 180)
)


# ---------------------------------------------------------------------
# 6.3 Validate reference coordinates against woreda boundaries
# ---------------------------------------------------------------------

# Prepare gps points.
gps_points <- gps_reference %>%
  st_as_sf(
    coords = c("longitude", "latitude"),
    crs = geographic_crs,
    remove = FALSE
  ) %>%
  st_transform(projected_crs)

# Prepare gps validation.
gps_validation <- st_join(
  gps_points,
  woreda_polygons %>%
    select(adm3_pcode, adm3_name, adm2_name),
  join = st_intersects,
  left = TRUE
) %>%
  st_drop_geometry() %>%
  rename(
    coordinate_woreda = adm3_name,
    coordinate_zone = adm2_name,
    coordinate_pcode = adm3_pcode
  ) %>%
  distinct(
    reference_id,
    coordinate_pcode,
    .keep_all = TRUE
  )

# Prepare kakuta validation.
kakuta_validation <- gps_validation %>%
  filter(location == "kakuta")

# Validate the required analysis conditions.
stopifnot(
  n_distinct(kakuta_validation$reference_id) == 7,
  all(
    !is.na(kakuta_validation$coordinate_pcode) &
      kakuta_validation$coordinate_pcode == "ET081205"
  )
)

# Prepare gps dictionary.
gps_dictionary <- gps_validation %>%
  filter(
    !is.na(coordinate_pcode),
    !is.na(kebele_key)
  )

# Export the table to the CSV results directory.
save_table(gps_validation, "GPS_reference_validation")
# Export the table to the CSV results directory.
save_table(kakuta_validation, "kakuta_coordinate_validation")


# ---------------------------------------------------------------------
# 6.4 Initial geographical agreement assessment
# ---------------------------------------------------------------------

# Prepare location validation.
location_validation <- geo_geocoding %>%
  count(
    adm3_pcode,
    official_woreda,
    kebele_key,
    name = "total_patients"
  ) %>%
  left_join(
    gps_validation,
    by = "kebele_key",
    relationship = "many-to-many",
    na_matches = "never"
  ) %>%
  mutate(
    validation_status = case_when(
      is.na(kebele_key) ~ "Missing kebele",
      is.na(reference_id) ~ "No GPS reference",
      is.na(coordinate_pcode) ~ "Outside study boundaries",
      adm3_pcode == coordinate_pcode ~ "Correct woreda",
      TRUE ~ "Woreda mismatch"
    )
  )

# Prepare kebele validation summary.
kebele_validation_summary <- location_validation %>%
  group_by(
    adm3_pcode,
    official_woreda,
    kebele_key
  ) %>%
  summarise(
    total_patients = first(total_patients),
    
    available_coordinates = n_distinct(
      reference_id,
      na.rm = TRUE
    ),
    
    valid_coordinates = n_distinct(
      reference_id[validation_status == "Correct woreda"],
      na.rm = TRUE
    ),
    
    validation_result = case_when(
      is.na(first(kebele_key)) ~ "Woreda only",
      valid_coordinates > 0 ~ "Valid kebele reference",
      available_coordinates == 0 ~ "No GPS reference",
      TRUE ~ "Geographical mismatch"
    ),
    
    .groups = "drop"
  )

# Validate the required analysis conditions.
stopifnot(
  sum(kebele_validation_summary$total_patients) ==
    nrow(geo_geocoding)
)

# Prepare initial geocoding summary.
initial_geocoding_summary <- kebele_validation_summary %>%
  group_by(validation_result) %>%
  summarise(
    patients = sum(total_patients),
    .groups = "drop"
  ) %>%
  mutate(
    percentage = round(
      100 * patients / sum(patients),
      2
    )
  )

# Export the table to the CSV results directory.
save_table(
  kebele_validation_summary,
  "kebele_validation_summary"
)

# Export the table to the CSV results directory.
save_table(
  initial_geocoding_summary,
  "initial_geocoding_summary"
)

# Export the table to the CSV results directory.
save_table(
  location_validation %>%
    filter(
      validation_status %in% c(
        "Woreda mismatch",
        "Outside study boundaries"
      )
    ),
  "geographical_discrepancies"
)

# Export the table to the CSV results directory.
save_table(
  kebele_validation_summary %>%
    filter(validation_result == "No GPS reference"),
  "kebeles_without_GPS_reference"
)


# ---------------------------------------------------------------------
# 6.5 Approved alternative woreda relationships
# ---------------------------------------------------------------------

# These relationships permit matching across selected administrative
# boundaries. Their geographical validity requires local verification.

# Prepare approved woredas.
approved_woredas <- tribble(
  ~recorded_woreda, ~alternative_woreda,
  "Karat Zuria", "Kolme",
  "Kolme",       "Karat Zuria",
  "Karat town",  "Karat Zuria",
  "Karat Zuria", "Karat town",
  "Hamer",       "Turmi town",
  "Turmi town",  "Hamer",
  "Nyngatom",    "Salamago",
  "Salamago",    "Nyngatom"
)

# Define the compatible woreda helper function.
compatible_woreda <- function(recorded, actual) {
  
  if (is.na(recorded) || is.na(actual)) {
    return(FALSE)
  }
  
  recorded == actual ||
    any(
      approved_woredas$recorded_woreda == recorded &
        approved_woredas$alternative_woreda == actual
    )
}


# ---------------------------------------------------------------------
# 6.6 Direct and conservative fuzzy kebele matching
# ---------------------------------------------------------------------

# Prepare patient locations.
patient_locations <- geo_geocoding %>%
  count(
    adm3_pcode,
    official_woreda,
    kebele_key,
    name = "total_patients"
  ) %>%
  mutate(
    matched_kebele = NA_character_,
    matched_woreda = NA_character_,
    matched_pcode = NA_character_,
    reference_latitude = NA_real_,
    reference_longitude = NA_real_,
    spelling_similarity = NA_real_,
    matching_method = NA_character_
  )

# Iterate through the specified analysis items.
for (i in seq_len(nrow(patient_locations))) {
  
  patient_name <- patient_locations$kebele_key[i]
  patient_woreda <- patient_locations$official_woreda[i]
  
  if (is.na(patient_name)) {
    
    patient_locations$matching_method[i] <-
      "Woreda - missing kebele"
    
    next
  }
  
  candidates <- gps_dictionary %>%
    filter(
      vapply(
        coordinate_woreda,
        function(w) compatible_woreda(patient_woreda, w),
        logical(1)
      )
    )
  
  if (nrow(candidates) == 0) {
    
    patient_locations$matching_method[i] <-
      "Woreda - unresolved kebele"
    
    next
  }
  
  selected <- candidates %>%
    filter(kebele_key == patient_name)
  
  if (nrow(selected) > 0) {
    
    match_method <- "Direct or manual spelling match"
    similarity <- 1
    
  } else {
    
    candidate_names <- candidates %>%
      distinct(kebele_key) %>%
      mutate(
        similarity = stringsim(
          patient_name,
          kebele_key,
          method = "jw",
          p = 0.1
        ),
        edit_distance = stringdist(
          patient_name,
          kebele_key,
          method = "osa"
        )
      ) %>%
      arrange(desc(similarity), edit_distance)
    
    best_similarity <- candidate_names$similarity[1]
    
    second_similarity <- if (
      nrow(candidate_names) > 1
    ) {
      candidate_names$similarity[2]
    } else {
      0
    }
    
    acceptable_match <-
      best_similarity >= 0.90 &&
      best_similarity - second_similarity >= 0.04 &&
      candidate_names$edit_distance[1] <= 2 &&
      nchar(patient_name) >= 5
    
    if (!acceptable_match) {
      
      patient_locations$matching_method[i] <-
        "Woreda - unresolved kebele"
      
      patient_locations$spelling_similarity[i] <-
        best_similarity
      
      next
    }
    
    selected <- candidates %>%
      filter(
        kebele_key == candidate_names$kebele_key[1]
      )
    
    match_method <- "Fuzzy spelling match"
    similarity <- best_similarity
  }
  
  # Prefer references within the originally assigned woreda.
  
  same_woreda <- selected %>%
    filter(coordinate_woreda == patient_woreda)
  
  if (nrow(same_woreda) > 0) {
    selected <- same_woreda
  }
  
  # Select the supplied reference nearest the median location.
  
  selected <- selected %>%
    mutate(
      centre_distance =
        (latitude - median(latitude))^2 +
        (
          cos(median(latitude) * pi / 180) *
            (longitude - median(longitude))
        )^2
    ) %>%
    arrange(centre_distance, reference_id) %>%
    slice_head(n = 1)
  
  patient_locations$matched_kebele[i] <- selected$location
  
  patient_locations$matched_woreda[i] <-
    selected$coordinate_woreda
  
  patient_locations$matched_pcode[i] <-
    selected$coordinate_pcode
  
  patient_locations$reference_latitude[i] <-
    selected$latitude
  
  patient_locations$reference_longitude[i] <-
    selected$longitude
  
  patient_locations$spelling_similarity[i] <- similarity
  
  patient_locations$matching_method[i] <- match_method
}

# Prepare patient locations.
patient_locations <- patient_locations %>%
  mutate(
    geographical_agreement = case_when(
      is.na(matched_woreda) ~ "Woreda fallback",
      official_woreda == matched_woreda ~ "Same woreda",
      TRUE ~ "Approved alternative woreda"
    )
  )

# Export the table to the CSV results directory.
save_table(patient_locations, "patient_location_matching")

# Export the table to the CSV results directory.
save_table(
  patient_locations %>%
    filter(matching_method == "Fuzzy spelling match"),
  "fuzzy_matching_log"
)


# ---------------------------------------------------------------------
# 6.7 Generate woreda fallback coordinates
# ---------------------------------------------------------------------

# Point-on-surface coordinates are used instead of geometric centroids
# to ensure that fallback points remain within their polygons.

# Prepare woreda centres.
woreda_centres <- woreda_polygons %>%
  st_point_on_surface() %>%
  st_transform(geographic_crs)

# Prepare centre xy.
centre_xy <- st_coordinates(woreda_centres)

# Prepare woreda lookup.
woreda_lookup <- tibble(
  adm3_pcode = woreda_centres$adm3_pcode,
  woreda_latitude = centre_xy[, 2],
  woreda_longitude = centre_xy[, 1]
)

# Export the table to the CSV results directory.
save_table(woreda_lookup, "woreda_fallback_coordinates")


# ---------------------------------------------------------------------
# 6.8 Final geocoded patient dataset
# ---------------------------------------------------------------------

# Prepare geo final.
geo_final <- geo_geocoding %>%
  left_join(
    patient_locations %>%
      select(-total_patients),
    by = c(
      "adm3_pcode",
      "official_woreda",
      "kebele_key"
    ),
    relationship = "many-to-one"
  ) %>%
  left_join(
    woreda_lookup,
    by = "adm3_pcode",
    relationship = "many-to-one"
  ) %>%
  mutate(
    final_kebele = coalesce(
      matched_kebele,
      kebele_standardised
    ),
    
    latitude = coalesce(
      reference_latitude,
      woreda_latitude
    ),
    
    longitude = coalesce(
      reference_longitude,
      woreda_longitude
    ),
    
    coordinate_woreda = coalesce(
      matched_woreda,
      official_woreda
    ),
    
    coordinate_pcode = coalesce(
      matched_pcode,
      adm3_pcode
    ),
    
    coordinate_source = case_when(
      !is.na(reference_latitude) ~ "Kebele reference",
      is.na(kebele_key) ~ "Woreda - missing kebele",
      TRUE ~ "Woreda - unresolved kebele"
    )
  )

# Validate the required analysis conditions.
stopifnot(
  nrow(geo_final) == nrow(geo_spatial_final),
  !anyNA(geo_final$latitude),
  !anyNA(geo_final$longitude),
  !anyNA(geo_final$coordinate_pcode),
  all(geo_final$adm3_pcode %in% woreda_polygons$adm3_pcode)
)

# Prepare geocoding coverage.
geocoding_coverage <- geo_final %>%
  group_by(
    coordinate_source,
    geographical_agreement
  ) %>%
  summarise(
    patients = n(),
    valid_outcomes = sum(!is.na(delayed_care)),
    delayed = sum(delayed_care, na.rm = TRUE),
    proportion_delayed = if_else(
      valid_outcomes > 0,
      delayed / valid_outcomes,
      NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    percentage = round(
      100 * patients / sum(patients),
      2
    )
  )

# Display the result for inspection.
print(geocoding_coverage)

# Export the table to the CSV results directory.
save_table(geocoding_coverage, "final_geocoding_coverage")

# Run this block only when its condition is satisfied.
if (export_patient_level) {
  
  save_table(
    geo_spatial_final,
    "geo_spatial_final"
  )
  
  save_table(
    geo_final,
    "geo_final_geocoded"
  )
}


# =====================================================================
# 7. SPATIAL ANALYSIS DATASETS
# =====================================================================

# Primary: patients with kebele reference coordinates.
# Strict: kebele references within the originally assigned woreda.
# Woreda: all eligible patients aggregated by assigned woreda.
# Full sample: includes kebele and woreda fallback coordinates.

# Prepare p.
p <- geo_final %>%
  filter(!is.na(delayed_care))

# Validate the required analysis conditions.
stopifnot(
  nrow(p) > 0,
  all(p$delayed_care %in% 0:1),
  all(is.finite(p$longitude)),
  all(is.finite(p$latitude)),
  all(abs(p$longitude) <= 180),
  all(abs(p$latitude) <= 90)
)

# Prepare boundaries.
boundaries <- woreda_polygons

# Prepare matched.
matched <- p %>%
  filter(coordinate_source == "Kebele reference")

# Prepare strict.
strict <- matched %>%
  filter(geographical_agreement == "Same woreda")

# Prepare analysis coverage.
analysis_coverage <- tibble(
  analysis = c(
    "Full spatial sample",
    "Primary kebele analysis",
    "Strict kebele analysis",
    "Woreda analysis"
  ),
  patients = c(
    nrow(p),
    nrow(matched),
    nrow(strict),
    nrow(p)
  ),
  delayed = c(
    sum(p$delayed_care),
    sum(matched$delayed_care),
    sum(strict$delayed_care),
    sum(p$delayed_care)
  )
) %>%
  mutate(
    proportion_delayed = delayed / patients
  )

# Display the result for inspection.
print(analysis_coverage)

# Export the table to the CSV results directory.
save_table(
  analysis_coverage,
  "spatial_analysis_sample_coverage"
)


# ---------------------------------------------------------------------
# 7.1 Wilson 95% confidence intervals
# ---------------------------------------------------------------------

# Define the add intervals helper function.
add_intervals <- function(data, confidence = 0.95) {
  
  n <- data$n
  q <- data$delayed / n
  
  z <- qnorm(1 - (1 - confidence) / 2)
  
  centre <- (
    q + z^2 / (2 * n)
  ) / (
    1 + z^2 / n
  )
  
  half_width <- (
    z * sqrt(
      q * (1 - q) / n +
        z^2 / (4 * n^2)
    )
  ) / (
    1 + z^2 / n
  )
  
  data %>%
    mutate(
      proportion = q,
      lower = pmax(0, centre - half_width),
      upper = pmin(1, centre + half_width),
      small_n = n < 5
    )
}


# ---------------------------------------------------------------------
# 7.2 Aggregate patients by unique reference coordinates
# ---------------------------------------------------------------------

# Define the make point units helper function.
make_point_units <- function(data) {
  
  stopifnot(
    nrow(data) > 0,
    !anyNA(data$coordinate_pcode)
  )
  
  references <- data %>%
    distinct(
      longitude,
      latitude,
      coordinate_pcode
    ) %>%
    st_as_sf(
      coords = c("longitude", "latitude"),
      crs = geographic_crs
    ) %>%
    st_transform(projected_crs)
  
  intersections <- st_intersects(
    references,
    boundaries
  )
  
  valid_references <- vapply(
    seq_len(nrow(references)),
    function(i) {
      references$coordinate_pcode[i] %in%
        boundaries$adm3_pcode[intersections[[i]]]
    },
    logical(1)
  )
  
  stopifnot(all(valid_references))
  
  units <- data %>%
    group_by(longitude, latitude) %>%
    summarise(
      kebele = paste(
        sort(unique(na.omit(final_kebele))),
        collapse = "; "
      ),
      
      coordinate_woreda = paste(
        sort(unique(coordinate_woreda)),
        collapse = "; "
      ),
      
      n = n(),
      delayed = sum(delayed_care),
      .groups = "drop"
    ) %>%
    mutate(unit_id = row_number()) %>%
    st_as_sf(
      coords = c("longitude", "latitude"),
      crs = geographic_crs,
      remove = FALSE
    ) %>%
    st_transform(projected_crs) %>%
    add_intervals()
  
  stopifnot(
    sum(units$n) == nrow(data),
    sum(units$delayed) == sum(data$delayed_care)
  )
  
  units
}

# Prepare primary.
primary <- make_point_units(matched)
# Prepare strict units.
strict_units <- make_point_units(strict)
# Prepare full units.
full_units <- make_point_units(p)

# Prepare woreda.
woreda <- boundaries %>%
  inner_join(
    p %>%
      group_by(adm3_pcode) %>%
      summarise(
        woreda = first(official_woreda),
        n = n(),
        delayed = sum(delayed_care),
        .groups = "drop"
      ),
    by = "adm3_pcode",
    relationship = "one-to-one"
  ) %>%
  mutate(unit_id = row_number()) %>%
  add_intervals()

# Validate the required analysis conditions.
stopifnot(
  sum(woreda$n) == nrow(p),
  sum(woreda$delayed) == sum(p$delayed_care)
)

# Export the table to the CSV results directory.
save_table(primary, "primary_kebele_descriptive_statistics")
# Export the table to the CSV results directory.
save_table(strict_units, "strict_kebele_descriptive_statistics")
# Export the table to the CSV results directory.
save_table(woreda, "woreda_descriptive_statistics")
# Export the table to the CSV results directory.
save_table(full_units, "full_sample_descriptive_statistics")


# =====================================================================
# 8. DESCRIPTIVE SPATIAL MAPS
# =====================================================================

# Construct the base map figure.
base_map <- ggplot() +
  geom_sf(
    data = boundaries,
    fill = "grey95",
    colour = "grey65",
    linewidth = 0.4
  ) +
  geom_sf(
    data = study_zones,
    fill = NA,
    colour = "grey30",
    linewidth = 0.6
  ) +
  labs(
    x = "Longitude",
    y = "Latitude"
  )


# ---------------------------------------------------------------------
# 8.1 Reusable delay proportion mapping function
# ---------------------------------------------------------------------

# Define the map delay helper function.
map_delay <- function(
    data,
    polygon = FALSE,
    option = "viridis",
    title,
    subtitle = study_subtitle
) {
  
  if (polygon) {
    
    plot <- base_map +
      geom_sf(
        data = data,
        aes(fill = proportion),
        colour = "grey40",
        linewidth = 0.4
      ) +
      scale_fill_viridis_c(
        option = option,
        direction = 1,
        limits = c(0, 1),
        labels = scales::label_percent(),
        na.value = "grey85"
      ) +
      labs(fill = "Delay proportion")
    
  } else {
    
    plot <- base_map +
      geom_sf(
        data = data,
        aes(
          colour = proportion,
          size = n
        ),
        alpha = 0.9
      ) +
      scale_colour_viridis_c(
        option = option,
        direction = 1,
        limits = c(0, 1),
        labels = scales::label_percent()
      ) +
      scale_size_area(max_size = 10) +
      labs(
        colour = "Delay proportion",
        size = "Patients",
        caption = paste(
          "Points represent reference locations,",
          "not patient household coordinates."
        )
      )
  }
  
  plot +
    labs(
      title = title,
      subtitle = subtitle
    )
}

# Construct the map kebele delay figure.
map_kebele_delay <- map_delay(
  primary,
  option = "turbo",
  title = "Treatment-Seeking Delay at Kebele Reference Locations",
  subtitle = sprintf(
    "Primary analysis | %s patients | %s locations",
    sum(primary$n),
    nrow(primary)
  )
)

# Construct the map strict delay figure.
map_strict_delay <- map_delay(
  strict_units,
  option = "turbo",
  title = "Treatment-Seeking Delay at Strictly Matched Locations",
  subtitle = sprintf(
    "Same-woreda references | %s patients | %s locations",
    sum(strict_units$n),
    nrow(strict_units)
  )
)

# Construct the map woreda delay figure.
map_woreda_delay <- map_delay(
  woreda,
  polygon = TRUE,
  option = "inferno",
  title = "Spatial Distribution of Treatment-Seeking Delay",
  subtitle = sprintf(
    "Woreda-level analysis | %s patients",
    sum(woreda$n)
  )
)

# Construct the map woreda counts figure.
map_woreda_counts <- base_map +
  geom_sf(
    data = woreda,
    aes(fill = n),
    colour = "grey40"
  ) +
  scale_fill_viridis_c(
    option = "viridis",
    direction = 1
  ) +
  geom_sf_text(
    data = woreda,
    aes(label = n),
    fontface = "bold",
    size = 3
  ) +
  labs(
    title = "Distribution of Observed VL Patients by Woreda",
    subtitle = study_subtitle,
    fill = "Patients",
    caption = "Counts represent observed patients, not population incidence."
  )

# Save and display the figure.
save_plot(map_kebele_delay, "kebele_delay")
# Save and display the figure.
save_plot(map_strict_delay, "strict_kebele_delay")
# Save and display the figure.
save_plot(map_woreda_delay, "woreda_delay")
# Save and display the figure.
save_plot(map_woreda_counts, "woreda_patient_counts")


# =====================================================================
# 9. SPATIAL WEIGHTS AND MONTE CARLO PERMUTATIONS
# =====================================================================

# ---------------------------------------------------------------------
# 9.1 Fixed-denominator random labelling
# ---------------------------------------------------------------------

# Permutations preserve the total number of delayed patients and
# the number of patients assigned to every spatial unit.

# Define the perm counts helper function.
perm_counts <- function(data, permutations = B) {
  
  n <- data$n
  
  stopifnot(
    all(n > 0),
    all(data$delayed >= 0),
    all(data$delayed <= n)
  )
  
  outcomes <- rep(
    rep(c(1L, 0L), nrow(data)),
    as.vector(
      rbind(data$delayed, n - data$delayed)
    )
  )
  
  groups <- rep(seq_along(n), n)
  
  simulated_counts <- replicate(
    permutations,
    as.numeric(
      rowsum(
        sample(outcomes),
        groups,
        reorder = FALSE
      )
    )
  )
  
  cbind(data$delayed, simulated_counts)
}


# ---------------------------------------------------------------------
# 9.2 Spatial neighbours
# ---------------------------------------------------------------------

# Define the make knn helper function.
make_knn <- function(data, k = primary_k) {
  
  coordinates <- st_coordinates(data)
  
  stopifnot(
    nrow(coordinates) > k,
    !anyDuplicated(as.data.frame(coordinates))
  )
  
  knn2nb(
    knearneigh(coordinates, k = k),
    sym = TRUE
  )
}

# Equal-tail, two-sided Monte Carlo p-value.

# Define the p two helper function.
p_two <- function(values) {
  
  if (any(!is.finite(values))) {
    return(NA_real_)
  }
  
  min(
    1,
    2 * min(
      mean(values >= values[1]),
      mean(values <= values[1])
    )
  )
}


# =====================================================================
# 10. GLOBAL AND LOCAL MORAN'S I
# =====================================================================

# Pearson binomial residuals account for unequal patient denominators.
# Local inference uses unconditional random labelling, rather than
# conventional conditional local Moran permutations.

# Define the calculate moran helper function.
calculate_moran <- function(
    data,
    counts,
    neighbours,
    local = TRUE
) {
  
  n <- data$n
  q <- sum(data$delayed) / sum(n)
  
  stopifnot(q > 0, q < 1)
  
  W <- nb2mat(
    neighbours,
    style = "W",
    zero.policy = TRUE
  )
  
  residuals <- (
    counts - n * q
  ) / sqrt(
    n * q * (1 - q)
  )
  
  residuals <- sweep(
    residuals,
    2,
    colMeans(residuals),
    "-"
  )
  
  spatial_lag <- W %*% residuals
  
  sum_squares <- colSums(residuals^2)
  sum_squares[sum_squares == 0] <- NA_real_
  
  global_I <- if (sum(W) > 0) {
    
    nrow(data) / sum(W) *
      colSums(residuals * spatial_lag) /
      sum_squares
    
  } else {
    
    rep(NA_real_, ncol(residuals))
  }
  
  global_result <- tibble(
    moran_I = global_I[1],
    p_value = p_two(global_I),
    spatial_units = nrow(data),
    isolates = sum(card(neighbours) == 0),
    components = n.comp.nb(neighbours)$nc,
    mean_neighbours = mean(card(neighbours)),
    patients = sum(data$n),
    delayed = sum(data$delayed),
    proportion_delayed = q,
    permutations = ncol(counts) - 1
  )
  
  if (!local) {
    return(global_result)
  }
  
  local_I <- sweep(
    residuals * spatial_lag,
    2,
    sum_squares / nrow(data),
    "/"
  )
  
  local_p <- apply(local_I, 1, p_two)
  
  local_p[card(neighbours) == 0] <- NA_real_
  
  local_fdr <- p.adjust(
    local_p,
    method = "BH"
  )
  
  data <- data %>%
    mutate(
      pearson_residual = residuals[, 1],
      spatial_lag = spatial_lag[, 1],
      local_I = local_I[, 1],
      local_p = local_p,
      local_fdr = local_fdr,
      
      cluster = case_when(
        is.na(local_fdr) ~ "Not estimable",
        
        local_fdr > alpha ~ "Not significant",
        
        pearson_residual > 0 &
          spatial_lag > 0 ~ "High-High",
        
        pearson_residual < 0 &
          spatial_lag < 0 ~ "Low-Low",
        
        pearson_residual > 0 &
          spatial_lag < 0 ~ "High-Low",
        
        pearson_residual < 0 &
          spatial_lag > 0 ~ "Low-High",
        
        TRUE ~ "Not significant"
      ),
      
      cluster = factor(
        cluster,
        levels = c("High-High", "Low-Low", "High-Low", "Low-High",
                   "Not significant", "Not estimable")
      )
    )
  
  list(
    global = global_result,
    units = data,
    neighbours = neighbours
  )
}


# ---------------------------------------------------------------------
# 10.1 Local Moran cluster mapping function
# ---------------------------------------------------------------------

# Define the map local moran helper function.
map_local_moran <- function(
    data,
    polygon = FALSE,
    option = "plasma",
    use_conventional_cluster_colours = FALSE,
    title,
    subtitle
) {
  
  if (polygon) {
    
    plot <- base_map +
      geom_sf(
        data = data,
        aes(fill = cluster),
        colour = "grey40",
        linewidth = 0.4
      ) +
      labs(fill = "Cluster type")
    
    if (use_conventional_cluster_colours) {
      
      plot <- plot +
        scale_fill_manual(
          values = c(
            "High-High" = "#B2182B",
            "Low-Low" = "#2166AC",
            "High-Low" = "#EF8A62",
            "Low-High" = "#67A9CF",
            "Not significant" = "grey80",
            "Not estimable" = "grey40"
          ),
          drop = FALSE
        )
      
    } else {
      
      plot <- plot +
        scale_fill_viridis_d(
          option = option,
          direction = 1,
          drop = FALSE
        )
    }
    
  } else {
    
    plot <- base_map +
      geom_sf(
        data = data,
        aes(
          colour = cluster,
          size = n
        ),
        alpha = 0.9
      ) +
      scale_size_area(max_size = 10) +
      labs(
        colour = "Cluster type",
        size = "Patients"
      )
    
    if (use_conventional_cluster_colours) {
      
      plot <- plot +
        scale_colour_manual(
          values = c(
            "High-High" = "#B2182B",
            "Low-Low" = "#2166AC",
            "High-Low" = "#EF8A62",
            "Low-High" = "#67A9CF",
            "Not significant" = "grey80",
            "Not estimable" = "grey40"
          ),
          drop = FALSE
        )
      
    } else {
      
      plot <- plot +
        scale_colour_viridis_d(
          option = option,
          direction = 1,
          drop = FALSE
        )
    }
  }
  
  plot +
    labs(
      title = title,
      subtitle = subtitle,
      caption = paste0(
        "Pearson binomial residuals; ",
        "Benjamini-Hochberg adjusted p-values; ",
        "significance level = ",
        alpha,
        "."
      )
    )
}


# ---------------------------------------------------------------------
# 10.2 Run primary, strict, and woreda-level analyses
# ---------------------------------------------------------------------

# Prepare analysis sets.
analysis_sets <- list(
  kebele_primary = primary,
  kebele_strict = strict_units,
  woreda = woreda
)

# Prepare analysis labels.
analysis_labels <- c(
  kebele_primary = "Primary Kebele Analysis",
  kebele_strict = "Strict Kebele Analysis",
  woreda = "Woreda-Level Analysis"
)

# Initialise the results list.
results <- list()
# Initialise the global results list.
global_results <- list()
# Initialise the sensitivity results list.
sensitivity_results <- list()

# Iterate through the specified analysis items.
for (analysis_name in names(analysis_sets)) {
  
  units <- analysis_sets[[analysis_name]]
  polygon <- analysis_name == "woreda"
  
  if (
    nrow(units) < 2 ||
    sum(units$delayed) == 0 ||
    sum(units$delayed) == sum(units$n) ||
    (!polygon && nrow(units) <= primary_k)
  ) {
    
    warning(
      "Insufficient spatial or outcome variation: ",
      analysis_name
    )
    
    next
  }
  
  counts <- perm_counts(units)
  
  neighbours <- if (polygon) {
    
    poly2nb(
      units,
      queen = TRUE
    )
    
  } else {
    
    make_knn(units, k = primary_k)
  }
  
  result <- calculate_moran(
    units,
    counts,
    neighbours
  )
  
  result$global <- result$global %>%
    mutate(
      analysis = analysis_name,
      weights = if (polygon) {
        "Queen contiguity"
      } else {
        paste0(primary_k, "-nearest neighbours")
      },
      .before = 1
    )
  
  # Calculate the number of neighbours and connected component for each spatial unit.
  neighbour_diagnostics <- tibble(
    unit_id = units$unit_id,
    number_of_neighbours = spdep::card(neighbours),
    component = spdep::n.comp.nb(neighbours)$comp.id
  )
  if (!polygon) {
    
    neighbour_distances <- nbdists(
      neighbours,
      st_coordinates(units)
    )
    
    neighbour_diagnostics$max_neighbour_km <- vapply(
      neighbour_distances,
      function(x) {
        if (length(x) == 0) {
          NA_real_
        } else {
          max(x) / 1000
        }
      },
      numeric(1)
    )
    
    # Reuse the same permutation matrix across alternative k values.
    
    sensitivity <- bind_rows(
      lapply(
        sensitivity_k,
        function(k) {
          
          if (nrow(units) <= k) {
            return(NULL)
          }
          
          calculate_moran(
            units,
            counts,
            make_knn(units, k),
            local = FALSE
          ) %>%
            mutate(
              analysis = analysis_name,
              k = k,
              .before = 1
            )
        }
      )
    )
    
    sensitivity_results[[analysis_name]] <- sensitivity
    
    save_table(
      sensitivity,
      paste0(analysis_name, "_knn_sensitivity")
    )
  }
  
  local_plot <- map_local_moran(
    result$units,
    polygon = polygon,
    option = "plasma",
    
    title = paste0(
      "Local Moran's I Clusters: ",
      analysis_labels[[analysis_name]]
    ),
    
    subtitle = sprintf(
      "%s patients | %s spatial units | FDR-adjusted inference",
      sum(units$n),
      nrow(units)
    )
  )
  
  save_plot(
    local_plot,
    paste0(analysis_name, "_local_moran")
  )
  
  save_table(
    result$units,
    paste0(analysis_name, "_local_moran_statistics")
  )
  
  save_table(
    neighbour_diagnostics,
    paste0(analysis_name, "_neighbour_diagnostics")
  )
  
  cluster_summary <- result$units %>%
    st_drop_geometry() %>%
    group_by(cluster) %>%
    summarise(
      spatial_units = n(),
      patients = sum(n),
      delayed = sum(delayed),
      proportion_delayed = delayed / patients,
      .groups = "drop"
    )
  
  save_table(
    cluster_summary,
    paste0(analysis_name, "_cluster_summary")
  )
  
  global_results[[analysis_name]] <- result$global
  results[[analysis_name]] <- result
}

# Prepare global moran summary.
global_moran_summary <- bind_rows(global_results)

# Prepare knn sensitivity summary.
knn_sensitivity_summary <- bind_rows(
  sensitivity_results
)

# Display the result for inspection.
print(global_moran_summary)

# Export the table to the CSV results directory.
save_table(
  global_moran_summary,
  "global_moran_summary"
)

# Export the table to the CSV results directory.
save_table(
  knn_sensitivity_summary,
  "knn_sensitivity_summary"
)



# =====================================================================
# 11. EXPLORATORY BERNOULLI CIRCULAR SPATIAL SCAN
# =====================================================================

# Search distance-defined circular windows for unusually high or low
# delay proportions. Monte Carlo inference uses the maximum statistic
# across all eligible windows to account for the spatial search.

# Define the bernoulli scan helper function.
bernoulli_scan <- function(
    data,
    counts,
    max_km = scan_max_km,
    min_patients = scan_min_patients,
    max_population = scan_max_population
) {
  
  coordinates <- st_coordinates(data)
  distance_matrix <- as.matrix(dist(coordinates))
  
  n <- data$n
  N <- sum(n)
  C <- sum(data$delayed)
  q <- C / N
  
  if (q <= 0 || q >= 1) {
    return(NULL)
  }
  
  windows <- list()
  centres <- numeric()
  radii <- numeric()
  
  for (i in seq_len(nrow(data))) {
    
    candidate_radii <- sort(
      unique(
        distance_matrix[
          i,
          distance_matrix[i, ] <= max_km * 1000
        ]
      )
    )
    
    for (radius in candidate_radii) {
      
      members <- which(
        distance_matrix[i, ] <= radius
      )
      
      window_population <- sum(n[members])
      
      if (
        window_population >= min_patients &&
        window_population <= N * max_population
      ) {
        
        windows[[length(windows) + 1L]] <- members
        
        centres <- c(centres, i)
        radii <- c(radii, radius / 1000)
      }
    }
  }
  
  if (length(windows) == 0) {
    return(NULL)
  }
  
  # Remove windows containing identical sets of spatial units.
  
  keep <- !duplicated(
    vapply(
      windows,
      paste,
      character(1),
      collapse = ","
    )
  )
  
  windows <- windows[keep]
  centres <- centres[keep]
  radii <- radii[keep]
  
  W <- matrix(
    0,
    nrow = length(windows),
    ncol = length(n)
  )
  
  for (i in seq_along(windows)) {
    W[i, windows[[i]]] <- 1
  }
  
  ns <- as.numeric(W %*% n)
  
  # Bernoulli log-likelihood ratio comparing inside and outside risks.
  
  calculate_llr <- function(a) {
    
    b <- C - a
    
    dbinom(
      a, ns, a / ns,
      log = TRUE
    ) +
      dbinom(
        b, N - ns, b / (N - ns),
        log = TRUE
      ) -
      dbinom(
        a, ns, q,
        log = TRUE
      ) -
      dbinom(
        b, N - ns, q,
        log = TRUE
      )
  }
  
  observed <- as.numeric(W %*% counts[, 1])
  
  observed_llr <- calculate_llr(observed)
  
  best <- which.max(observed_llr)
  
  null_distribution <- vapply(
    seq.int(2, ncol(counts)),
    function(j) {
      
      simulated <- as.numeric(
        W %*% counts[, j]
      )
      
      max(calculate_llr(simulated))
    },
    numeric(1)
  )
  
  inside <- observed[best] / ns[best]
  
  outside <- (
    C - observed[best]
  ) / (
    N - ns[best]
  )
  
  centre_index <- centres[best]
  
  result <- tibble(
    centre = centre_index,
    centre_longitude = data$longitude[centre_index],
    centre_latitude = data$latitude[centre_index],
    radius_km = radii[best],
    total_patients = N,
    total_delayed = C,
    n_inside = ns[best],
    n_outside = N - ns[best],
    delayed_inside = observed[best],
    delayed_outside = C - observed[best],
    expected_delayed = ns[best] * q,
    proportion_inside = inside,
    proportion_outside = outside,
    RR = inside / outside,
    LLR = observed_llr[best],
    
    p_value = (
      1 + sum(
        null_distribution >= observed_llr[best]
      )
    ) / ncol(counts),
    
    direction = case_when(
      inside > outside ~ "High-delay",
      inside < outside ~ "Low-delay",
      TRUE ~ "Equal"
    ),
    
    windows_tested = length(windows),
    permutations = ncol(counts) - 1
  )
  
  list(
    result = result,
    members = windows[[best]],
    null_distribution = null_distribution
  )
}


# ---------------------------------------------------------------------
# 11.1 Full-sample spatial scan
# ---------------------------------------------------------------------

# exploratory patterns of assigned reference locations.

# Set the random seed for reproducibility.
set.seed(123)

# Prepare full scan.
full_scan <- bernoulli_scan(
  full_units,
  perm_counts(full_units)
)

# Run this block only when its condition is satisfied.
if (!is.null(full_scan)) {
  
  best <- full_scan$result
  
  print(best)
  
  save_table(
    best,
    "full_sample_spatial_scan"
  )
  
  save_table(
    full_units[full_scan$members, ],
    "full_sample_spatial_scan_members"
  )
  
  scan_plot <- map_delay(
    full_units,
    option = "turbo",
    
    title = "Bernoulli Spatial Scan of Treatment-Seeking Delay for VL",
    
    subtitle = sprintf(
      "%s cluster | RR = %.2f | LLR = %.2f | p = %.4f",
      best$direction,
      best$RR,
      best$LLR,
      best$p_value
    )
  ) +
    labs(
      #caption = paste(
        #"Includes kebele and woreda fallback coordinates.",
        #"Solid boundary: significant; dashed: not significant."
      #)
    )
  
  if (best$radius_km > 0) {
    
    scan_circle <- st_buffer(
      st_geometry(full_units[best$centre, ]),
      best$radius_km * 1000
    )
    
    scan_plot <- scan_plot +
      geom_sf(
        data = scan_circle,
        fill = NA,
        colour = "black",
        linewidth = 1.1,
        linetype = if (
          best$p_value <= alpha
        ) {
          "solid"
        } else {
          "dashed"
        }
      )
    
  } else {
    
    scan_plot <- scan_plot +
      geom_sf(
        data = full_units[best$centre, ],
        shape = 1,
        size = 12,
        colour = "black",
        stroke = 1.2
      ) +
      labs(
        caption = paste0(
          "The statistically significant high-delay cluster encompasses\n",
          "Kuchuru kebele in Nyangatom woreda and Bongozo kebele in Salamago woreda."
        )
      )
  }
  # Change the basemap fill colour for the adjusted spatial scan only.
  #adjusted_scan_plot$layers[[1]]$aes_params$fill <- "#FFFFF0"
  adjusted_scan_plot$layers[[1]]$aes_params$fill <- "white"
  
  save_plot(
    scan_plot,
    "full_sample_spatial_scan"
  )
  
} else {
  
  message("No eligible full-sample spatial scan window.")
}


# =====================================================================
# 11.2 YEAR-ADJUSTED BERNOULLI SPATIAL SCAN SENSITIVITY ANALYSIS
# =====================================================================

# Prepare the original full-sample patients with known calendar years.
scan_year_data <- p %>%
  select(-any_of("year")) %>%
  left_join(
    patient_years,
    by = c("patient_id", "source"),
    relationship = "many-to-one"
  ) %>%
  filter(
    !is.na(year),
    delayed_care %in% c(0, 1)
  )

# Summarise the analytical population by calendar year.
scan_year_summary <- scan_year_data %>%
  group_by(year) %>%
  summarise(
    total_patients = n(),
    delayed_patients = sum(delayed_care),
    non_delayed_patients = sum(delayed_care == 0),
    prevalence = round(100 * mean(delayed_care), 2),
    .groups = "drop"
  )

# Display the annual distribution of the scan population.
print(scan_year_summary)

# Save the annual distribution of the scan population.
save_table(
  scan_year_summary,
  "year_adjusted_scan_population"
)

# Aggregate patients using the original spatial unit construction.
year_scan_units <- make_point_units(scan_year_data)

# Assign each patient to the corresponding spatial unit.
scan_year_data <- scan_year_data %>%
  left_join(
    year_scan_units %>%
      st_drop_geometry() %>%
      select(longitude, latitude, unit_id),
    by = c("longitude", "latitude"),
    relationship = "many-to-one"
  )

# Verify consistency between individual patients and spatial units.
stopifnot(
  !anyNA(scan_year_data$unit_id),
  sum(year_scan_units$n) == nrow(scan_year_data),
  sum(year_scan_units$delayed) ==
    sum(scan_year_data$delayed_care)
)

# Identify patient outcomes and corresponding spatial units.
year_scan_y <- as.integer(scan_year_data$delayed_care)

# Identify the spatial unit index for every patient.
year_scan_index <- match(
  scan_year_data$unit_id,
  year_scan_units$unit_id
)

# Group individual patients by calendar year.
year_scan_groups <- split(
  seq_len(nrow(scan_year_data)),
  scan_year_data$year
)

# Construct the patient-to-spatial-unit membership matrix.
year_scan_membership <- Matrix::sparseMatrix(
  i = year_scan_index,
  j = seq_len(nrow(scan_year_data)),
  x = 1,
  dims = c(
    nrow(year_scan_units),
    nrow(scan_year_data)
  )
)

# Initialise the matrix of observed and simulated delayed counts.
year_scan_counts <- matrix(
  0,
  nrow = nrow(year_scan_units),
  ncol = 10000
)

# Store observed delayed counts in the first column.
year_scan_counts[, 1] <- as.numeric(
  year_scan_membership %*% year_scan_y
)

# Verify that observed counts match the aggregated spatial units.
stopifnot(
  all(year_scan_counts[, 1] == year_scan_units$delayed)
)

# Set the random seed for reproducibility.
set.seed(123)

# Generate 9,999 permutations restricted within calendar years.
for (b in 2:ncol(year_scan_counts)) {
  
  simulated_y <- year_scan_y
  
  for (ids in year_scan_groups) {
    
    simulated_y[ids] <-
      year_scan_y[ids[sample.int(length(ids))]]
    
  }
  
  year_scan_counts[, b] <- as.numeric(
    year_scan_membership %*% simulated_y
  )
}

# Verify that all permutations preserve the total delayed count.
stopifnot(
  all(
    colSums(year_scan_counts) ==
      sum(year_scan_y)
  )
)

# Set the random seed for the comparable unadjusted analysis.
set.seed(123)

# Run the unadjusted scan on patients with known calendar years.
comparable_unadjusted_scan <- bernoulli_scan(
  year_scan_units,
  perm_counts(year_scan_units)
)

# Run the scan using year-restricted Monte Carlo permutations.
adjusted_scan <- bernoulli_scan(
  year_scan_units,
  year_scan_counts
)

# Verify that both scans returned eligible scanning windows.
stopifnot(
  !is.null(comparable_unadjusted_scan),
  !is.null(adjusted_scan)
)

# Extract the results of the year-adjusted scan.
adjusted_best <- adjusted_scan$result

# Calculate annual delay probabilities within the scan population.
year_baseline_risk <- tapply(
  year_scan_y,
  scan_year_data$year,
  mean
)

# Identify patients belonging to the selected scanning window.
adjusted_inside <- year_scan_index %in%
  adjusted_scan$members

# Calculate the expected number of delayed patients accounting for year.
adjusted_expected <- sum(
  year_baseline_risk[
    as.character(scan_year_data$year[adjusted_inside])
  ]
)

# Add year-adjusted expected counts and observed-to-expected ratio.
adjusted_best <- adjusted_best %>%
  rename(
    expected_delayed_unadjusted = expected_delayed
  ) %>%
  mutate(
    expected_delayed_year_adjusted = adjusted_expected,
    observed_expected_ratio = if_else(
      adjusted_expected > 0,
      delayed_inside / adjusted_expected,
      NA_real_
    ),
    adjusted_direction = case_when(
      delayed_inside > adjusted_expected ~ "High-delay",
      delayed_inside < adjusted_expected ~ "Low-delay",
      TRUE ~ "Equal"
    ),
    significant = p_value <= alpha
  )

# Display the year-adjusted scan results.
print(
  adjusted_best,
  width = Inf
)

# Compare the original, comparable unadjusted and adjusted scans.
scan_comparison <- bind_rows(
  
  full_scan$result %>%
    mutate(
      analysis = "Original unadjusted scan"
    ),
  
  comparable_unadjusted_scan$result %>%
    mutate(
      analysis = "Unadjusted scan: known years"
    ),
  
  adjusted_best %>%
    mutate(
      analysis = "Year-adjusted permutation scan"
    )
  
) %>%
  select(
    analysis,
    total_patients,
    total_delayed,
    centre_longitude,
    centre_latitude,
    radius_km,
    n_inside,
    delayed_inside,
    RR,
    LLR,
    p_value,
    direction
  ) %>%
  mutate(
    significant = if_else(
      p_value <= alpha,
      "Yes",
      "No"
    )
  )

# Display the comparison between spatial scan analyses.
print(
  scan_comparison,
  width = Inf
)

# Save the year-adjusted spatial scan results.
save_table(
  adjusted_best,
  "year_adjusted_spatial_scan"
)

# Save the spatial units belonging to the selected scanning window.
save_table(
  year_scan_units[adjusted_scan$members, ],
  "year_adjusted_spatial_scan_members"
)

# Save the comparison of all three spatial scan analyses.
save_table(
  scan_comparison,
  "spatial_scan_sensitivity_comparison"
)

# Construct the year-adjusted spatial scan map.
adjusted_scan_plot <- map_delay(
  year_scan_units,
  option = "plasma",
  title = "Year-Adjusted Spatial Scan of Treatment-Seeking Delay for VL",
  subtitle = sprintf(
    "%s window | O/E = %.2f | Adjusted p = %.4f",
    adjusted_best$adjusted_direction,
    adjusted_best$observed_expected_ratio,
    adjusted_best$p_value
  )
) +
  labs(
    caption = paste0(
      "Monte Carlo permutations were restricted within calendar years.\n"
    )
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.caption = element_text(
      face = "italic",
      hjust = 0,
      size = 10
    )
  )

# Add the selected scanning window to the map.
if (adjusted_best$radius_km > 0) {
  
  adjusted_scan_circle <- st_buffer(
    st_geometry(
      year_scan_units[adjusted_best$centre, ]
    ),
    adjusted_best$radius_km * 1000
  )
  
  adjusted_scan_plot <- adjusted_scan_plot +
    geom_sf(
      data = adjusted_scan_circle,
      fill = NA,
      colour = "black",
      linewidth = 1.1,
      linetype = if (
        adjusted_best$p_value <= alpha
      ) {
        "solid"
      } else {
        "dashed"
      }
    )
  
} else {
  
  adjusted_scan_plot <- adjusted_scan_plot +
    geom_sf(
      data = year_scan_units[adjusted_best$centre, ],
      shape = 1,
      size = 12,
      colour = "black",
      stroke = 1.2
    ) +
    labs(
      caption = paste0(
        "Monte Carlo permutations were restricted within calendar years.\n",
        "Zero-radius window: outlined reference location.\n",
        "Refer to the adjusted Monte Carlo p-value for significance."
      )
    )
}
# Change the basemap fill colour for the adjusted spatial scan only.
adjusted_scan_plot$layers[[1]]$aes_params$fill <- "#FFFFF0"
# Save and display the year-adjusted spatial scan map.
save_plot(
  adjusted_scan_plot,
  "year_adjusted_spatial_scan"
)

# Display the final sensitivity analysis summary.
cat(
  "\n================================================\n",
  "YEAR-ADJUSTED SPATIAL SCAN SENSITIVITY ANALYSIS\n",
  "================================================\n",
  "Original scan population:", nrow(p), "\n",
  "Patients excluded due to missing year:",
  sum(is.na(
    patient_years$year[
      match(
        paste(p$patient_id, p$source),
        paste(patient_years$patient_id, patient_years$source)
      )
    ]
  )), "\n",
  "Adjusted scan population:", nrow(scan_year_data), "\n",
  "Observed delayed patients:",
  adjusted_best$delayed_inside, "\n",
  "Expected delayed patients after year adjustment:",
  round(adjusted_expected, 2), "\n",
  "Observed-to-expected ratio:",
  round(adjusted_best$observed_expected_ratio, 2), "\n",
  "Original unadjusted p-value:",
  full_scan$result$p_value, "\n",
  "Comparable unadjusted p-value:",
  comparable_unadjusted_scan$result$p_value, "\n",
  "Year-adjusted p-value:",
  adjusted_best$p_value, "\n",
  "Statistically significant after year adjustment:",
  ifelse(adjusted_best$p_value <= alpha, "Yes", "No"), "\n",
  "================================================\n"
)

# =====================================================================
# 12. REPRODUCIBILITY AND ANALYSIS SUMMARY
# =====================================================================

# Prepare analysis settings.
analysis_settings <- tibble(
  parameter = c(
    "Study region",
    "Study zones",
    "Projected CRS",
    "Geographic CRS",
    "Delay threshold",
    "Random seed",
    "Monte Carlo permutations",
    "Significance level",
    "Primary k",
    "Sensitivity k",
    "Maximum scan radius (km)",
    "Minimum scan patients",
    "Maximum scan population fraction",
    "Plot resolution (DPI)"
  ),
  
  value = as.character(
    c(
      selected_region,
      paste(selected_zones, collapse = "; "),
      projected_crs,
      geographic_crs,
      delay_threshold,
      123,
      B,
      alpha,
      primary_k,
      paste(sensitivity_k, collapse = "; "),
      scan_max_km,
      scan_min_patients,
      scan_max_population,
      plot_dpi
    )
  )
)

# Export the table to the CSV results directory.
save_table(
  analysis_settings,
  "analysis_settings"
)

# Prepare package versions.
package_versions <- tibble(
  package = packages,
  version = vapply(
    packages,
    function(x) as.character(packageVersion(x)),
    character(1)
  )
)

# Export the table to the CSV results directory.
save_table(
  package_versions,
  "package_versions"
)

# Export the R session information.
writeLines(
  capture.output(sessionInfo()),
  file.path(results_dir, "session_info.txt")
)

# Print the patient selection and exclusion summary.
cat(
  "\nPATIENT SELECTION AND EXCLUSION SUMMARY\n",
  "----------------------------------------\n",
  "Original patient records: ", nrow(geo_master_final), "\n",
  "Excluded due to geographical reasons: ",
  nrow(geo_master_final) - sum(outcome_summary$total_patients), "\n",
  "Geographically eligible patients: ",
  sum(outcome_summary$total_patients), "\n",
  "Excluded due to missing delay status/outcome var: ",
  sum(outcome_summary$missing_outcomes), "\n",
  "Total excluded patients: ",
  nrow(geo_master_final) - nrow(geo_spatial_final), "\n",
  "Final analytical sample: ", nrow(geo_spatial_final), "\n",
  "Delayed patients: ", sum(geo_spatial_final$delayed_care == 1), "\n",
  "Non-delayed patients: ", sum(geo_spatial_final$delayed_care == 0), "\n",
  "Overall delay prevalence: ",
  sprintf("%.2f%%", 100 * mean(geo_spatial_final$delayed_care)), "\n",
  sep = ""
)

# =====================================================================
# TEMPORAL DISTRIBUTION AND ANNUAL TREND OF VL PATIENTS
# =====================================================================

# Rename the original datasets for easier identification.
Current_VL_Prospective_Data <- patient_data
VIPCARE_Retro_Data <- retro_data
VIPCARE_Prospective_Data <- Prospect_data


# ---------------------------------------------------------------------
# 1. Extract and harmonise the year variable
# ---------------------------------------------------------------------

# Extract the year from each of the three datasets.
patient_years <- bind_rows(
  
  Current_VL_Prospective_Data %>%
    transmute(
      patient_id = as.character(record_id),
      source = "patient_data",
      year = 2026L
    ),
  
  VIPCARE_Retro_Data %>%
    transmute(
      patient_id = as.character(record_id_n),
      source = "retro_data",
      year = as.integer(as.character(year))
    ),
  
  VIPCARE_Prospective_Data %>%
    transmute(
      patient_id = as.character(Record.ID.Meron),
      source = "Prospect_data",
      year = as.integer(
        stringr::str_extract(date_rk39, "(19|20)[0-9]{2}")
      )
    )
)

# Attach the year variable to the combined geographical dataset.
geo_combined <- geo_combined %>%
  select(-any_of("year")) %>%
  left_join(
    patient_years,
    by = c("patient_id", "source"),
    relationship = "many-to-one"
  )

# Attach the year variable to the final cleaned analytical dataset.
geo_spatial_final <- geo_spatial_final %>%
  select(-any_of("year")) %>%
  left_join(
    patient_years,
    by = c("patient_id", "source"),
    relationship = "many-to-one"
  )

# Verify the extracted years and identify missing temporal information.
geo_combined %>%
  count(source, year)


# ---------------------------------------------------------------------
# 2. Calculate annual patient counts
# ---------------------------------------------------------------------

# Calculate annual patient counts by study and data source.
annual_cases <- geo_combined %>%
  filter(!is.na(year)) %>%
  mutate(
    study_source = recode(
      source,
      "patient_data" = "Current Prospective",
      "retro_data" = "VIPCARE Retrospective",
      "Prospect_data" = "VIPCARE Prospective"
    )
  ) %>%
  count(year, study_source, name = "patients")

# Calculate the total number of patients per year.
annual_totals <- annual_cases %>%
  group_by(year) %>%
  summarise(
    total_patients = sum(patients),
    .groups = "drop"
  ) %>%
  arrange(year)

# Display annual patient counts by data source.
annual_cases

# Display the overall annual patient counts.
annual_totals

# Export annual patient counts by data source.
save_table(annual_cases, "annual_patient_distribution")

# Export overall annual patient counts.
save_table(annual_totals, "annual_patient_totals")


# ---------------------------------------------------------------------
# 3. Stacked bar plot: Annual distribution by data source
# ---------------------------------------------------------------------

# Construct the annual patient distribution bar plot.
plot_annual_cases <- ggplot(
  annual_cases,
  aes(
    x = factor(year),
    y = patients,
    fill = study_source
  )
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = patients),
    position = position_stack(vjust = 0.5),
    fontface = "bold",
    colour = "white",
    size = 4
  ) +
  geom_text(
    data = annual_totals,
    aes(
      x = factor(year),
      y = total_patients,
      label = total_patients
    ),
    inherit.aes = FALSE,
    vjust = -0.6,
    fontface = "bold",
    size = 4.5
  ) +
  scale_fill_viridis_d(
    option = "plasma",
    end = 0.80
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    title = "Annual Distribution of VL Patients",
    subtitle = "Current and VIPCARE Study Populations",
    x = "Year",
    y = "Number of patients",
    fill = "Study data source"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold"),
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.direction = "vertical",
    legend.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

# Save and display the annual distribution bar plot.
save_plot(
  plot_annual_cases,
  "Annual_Patient_Distribution",
  width = 10,
  height = 6
)



# Construct the annual patient distribution bar plot.
plot_annual_cases <- ggplot(
  annual_cases,
  aes(
    x = factor(year),
    y = patients,
    fill = study_source
  )
) +
  annotate(
    "rect",
    xmin = 1.5,
    xmax = 2.5,
    ymin = -Inf,
    ymax = Inf,
    fill = "orange",
    alpha = 0.12
  ) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = patients),
    position = position_stack(vjust = 0.5),
    fontface = "bold",
    colour = "white",
    size = 4
  ) +
  geom_text(
    data = annual_totals,
    aes(
      x = factor(year),
      y = total_patients,
      label = total_patients
    ),
    inherit.aes = FALSE,
    vjust = -0.6,
    fontface = "bold",
    size = 4.5
  ) +
  annotate(
    "text",
    x = 2,
    y = max(annual_totals$total_patients) * 1.12,
    label = "VL outbreak year",
    colour = "darkorange3",
    fontface = "bold",
    size = 3.5
  ) +
  scale_fill_viridis_d(
    option = "plasma",
    end = 0.80
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.20))
  ) +
  labs(
    title = "Annual Distribution of VL Patients",
    subtitle = paste0(
      "Current and VIPCARE Study Populations (N = ",
      sum(annual_totals$total_patients),
      ")"
    ),
    x = "Year",
    y = "Number of patients",
    fill = "Study data source",
    caption = paste0(
      "The shaded area highlights 2023, which coincided with a reported VL outbreak.\n",
      "Counts represent study participants rather than population-level VL incidence.\n",
      sum(is.na(geo_combined$year)),
      " patients were excluded due to missing year information."
    )
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold"),
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.direction = "vertical",
    legend.background = element_rect(
      fill = "white",
      colour = NA
    ),
    plot.caption = element_text(
      face = "italic",
      hjust = 0,
      size = 10,
      margin = margin(t = 15)
    )
  )

# Save and display the annual distribution bar plot.
save_plot(
  plot_annual_cases,
  "Annual_Patient_Distribution",
  width = 10,
  height = 6
)

# ---------------------------------------------------------------------
# 4. Line plot: Overall annual temporal trend
# ---------------------------------------------------------------------

# Construct the overall annual patient trend line plot.
plot_annual_trend <- ggplot(
  annual_totals,
  aes(
    x = year,
    y = total_patients
  )
) +
  geom_line(
    colour = "#2166AC",
    linewidth = 1.3
  ) +
  geom_point(
    colour = "#2166AC",
    size = 4
  ) +
  geom_text(
    aes(label = total_patients),
    vjust = -1,
    fontface = "bold",
    size = 4.5
  ) +
  scale_x_continuous(
    breaks = seq(
      min(annual_totals$year),
      max(annual_totals$year),
      by = 1
    )
  ) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Annual Trend of Recorded VL Patients",
    subtitle = "Combined Current and VIPCARE Study Populations",
    x = "Year",
    y = "Number of patients"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold")
  )

# Save and display the annual trend line plot.
save_plot(
  plot_annual_trend,
  "Annual_Patient_Trend",
  width = 10,
  height = 6
)







# =====================================================================
# TEMPORAL DISTRIBUTION OF TREATMENT-SEEKING DELAY assessing the effect of the outbreak in 2023
# =====================================================================

# Calculate annual delay prevalence in the final analytical population.
annual_delay <- geo_spatial_final %>%
  filter(!is.na(year)) %>%
  group_by(year) %>%
  summarise(
    total_patients = n(),
    delayed_patients = sum(delayed_care == 1),
    non_delayed_patients = sum(delayed_care == 0),
    prevalence = round(100 * mean(delayed_care), 2),
    .groups = "drop"
  )

# Display annual treatment-seeking delay prevalence.
annual_delay

# Calculate delay prevalence by year and woreda.
woreda_annual_delay <- geo_spatial_final %>%
  filter(!is.na(year)) %>%
  group_by(
    year,
    official_zone,
    official_woreda
  ) %>%
  summarise(
    total_patients = n(),
    delayed_patients = sum(delayed_care == 1),
    non_delayed_patients = sum(delayed_care == 0),
    prevalence = round(100 * mean(delayed_care), 2),
    .groups = "drop"
  )

# Display the geographical and temporal distribution of delay.
print(woreda_annual_delay, n = Inf)

# Examine the association between year and delay status.
table(
  geo_spatial_final$year,
  geo_spatial_final$delayed_care
)

# Export the annual delay prevalence results.
save_table(annual_delay, "annual_delay_prevalence")

# Export the annual woreda-level delay prevalence results.
save_table(woreda_annual_delay, "woreda_annual_delay_prevalence")


#----=============================
# Construct the annual treatment-seeking delay prevalence plot.
plot_annual_delay <- ggplot(
  annual_delay,
  aes(x = year, y = prevalence)
) +
  # Highlight the outbreak-associated calendar year.
  annotate(
    "rect",
    xmin = 2022.5,
    xmax = 2023.5,
    ymin = -Inf,
    ymax = Inf,
    fill = "orange",
    alpha = 0.12
  ) +
  annotate(
    "text",
    x = 2023,
    y = 98,
    label = "VL outbreak year",
    colour = "darkorange3",
    fontface = "bold",
    size = 3.5
  ) +
  geom_line(
    colour = "#2166AC",
    linewidth = 1.2
  ) +
  geom_point(
    colour = "#2166AC",
    size = 4
  ) +
  geom_text(
    aes(
      label = paste0(
        prevalence, "%\n(n = ", total_patients, ")"
      )
    ),
    vjust = -0.8,
    fontface = "bold",
    size = 4
  ) +
  scale_x_continuous(
    breaks = 2022:2026
  ) +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    labels = scales::label_number(suffix = "%"),
    expand = expansion(mult = c(0, 0.15))
  ) +
  coord_cartesian(ylim = c(0, 100), clip = "off") +
  labs(
    title = "Annual Prevalence of Delayed Treatment Seeking",
    subtitle = "Current and VIPCARE Study Populations",
    x = "Year",
    y = "Prevalence of delay (%)"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold")
  )

# Save and display the annual delay prevalence plot.
save_plot(
  plot_annual_delay,
  "Annual_Delay_Prevalence_Trend",
  width = 10,
  height = 6
)

#Note: Of 490 eligible patients, one VIPCARE prospective patient was excluded from the temporal analysis due to missing year information but retained in the pooled spatial analysis.

# calculate 
# Calculate the temporal composition of patients in each woreda.
woreda_year_distribution <- geo_spatial_final %>%
  filter(!is.na(year)) %>%
  count(
    official_zone,
    official_woreda,
    year,
    name = "patients"
  ) %>%
  tidyr::pivot_wider(
    names_from = year,
    values_from = patients,
    values_fill = 0
  )

# Display the distribution of patients across woredas and years.
print(woreda_year_distribution, n = Inf, width = Inf)



# Verify the number of patients with and without year information.
geo_spatial_final %>%
  summarise(
    total_patients = n(),
    known_year = sum(!is.na(year)),
    missing_year = sum(is.na(year))
  )

# Identify patients with missing year information.
geo_spatial_final %>%
  filter(is.na(year)) %>%
  select(patient_id, source, delayed_care)






save.image(file = "CORAL Results/Spatial analysis/Results/GeoSpatial Objects.RData")




library(ggplot2)
library(grid)

# ============================================================
# 1. DEFINE BOXES
# ============================================================

boxes <- data.frame(
  x = c(
    0.35, 0.35, 0.35, 0.35, 0.35, 0.35, 0.35, 0.35, 0.35,
    5.55, 5.55, 5.55, 5.55, 5.55, 5.55, 5.55, 5.55,
    10.75, 10.75, 10.75, 10.75, 10.75, 10.75, 10.75, 10.75,
    0.35, 5.55, 10.75, 3.3
  ),
  
  y = c(
    0.18, 1.02, 1.75, 2.48, 2.86, 3.72, 4.1, 4.96, 5.75,
    1.02, 1.75, 2.48, 2.86, 3.72, 4.1, 4.96, 5.75,
    1.02, 1.75, 2.48, 3.21, 3.94, 4.67, 5.75, 6.95,
    7.65, 7.65, 7.65, 9.1
  ),
  
  w = c(
    15.3, rep(4.9, 27), 9.4
  ),
  
  h = c(
    0.62, 0.5, 0.52, 0.3, 0.64, 0.3, 0.64, 0.52, 0.64,
    0.5, 0.52, 0.3, 0.64, 0.3, 0.64, 0.52, 0.64,
    0.5, 0.64, 0.64, 0.64, 0.64, 0.64, 0.64, 0.55,
    0.8, 0.8, 0.8, 0.7
  ),
  
  label = c(
    
    # Main title
    "Study Architecture: Visceral Leishmaniasis Treatment-Seeking Delay",
    
    # Column 1: Current prospective study
    "01  Current Prospective Study",
    "2025-2026: Facility-based survey",
    "Health facilities",
    "Alduba HC, Kangatin HC, Assile HC,\nTurmi HC/PH and Jinka General Hospital",
    "Data collectors",
    "Two trained healthcare professionals\nper participating health facility",
    "Consecutive recruitment; structured interviews",
    "Survey dataset: n = 92\nTreatment-seeking delay",
    
    # Column 2: Current qualitative study
    "02  Current Qualitative Study",
    "2025-2026: Purposive Recruitment",
    "Health facilities",
    "Jinka General Hospital & \nTurmi Primary Hospital",
    "Data collectors",
    "Two multilingual lead interviewers with assistants",
    "12 patient/caregiver IDIs; 10 provider KIIs",
    "Interview dataset: n = 22\nTranscription, translation and coding",
    
    # Column 3: Existing VIPCARE data
    "03  Existing VIPCARE Data",
    "2022-2025: Jinka General Hospital",
    "VIPCARE study",
    "Retrospective and prospective records",
    "Existing dataset: n = 508",
    "Previous regression analyses completed \nUsed only for Geospatial analysis",
    "Screening and eligibility assessment",
    "Harmonised spatial dataset\nEligible VIPCARE and current survey records",
    
    # Analytical components
    "Quantitative analysis\nDescriptive statistics; Logistic regression",
    "Qualitative analysis\nThematic analysis",
    "Geospatial analysis\nMapping, autocorrelation and spatial scan",
    
    # Integrated interpretation
    "Integrated interpretation\nAgreement, complementary insights and differences"
  ),
  
  edge = c(
    "#17364D",
    rep("#237F70", 8),
    rep("#8261A6", 8),
    rep("#3976A3", 8),
    "#237F70", "#8261A6", "#3976A3", "#17364D"
  ),
  
  fill = c(
    "#17364D",
    
    # Prospective study
    "#237F70", "#E7F4F0", "#237F70", "#E7F4F0",
    "#237F70", "#E7F4F0", "#E7F4F0", "#E7F4F0",
    
    # Qualitative study
    "#8261A6", "#F1EBF8", "#8261A6", "#F1EBF8",
    "#8261A6", "#F1EBF8", "#F1EBF8", "#F1EBF8",
    
    # VIPCARE data
    "#3976A3", "#EAF2F8", "#EAF2F8", "#EAF2F8",
    "#EAF2F8", "#EAF2F8", "#EAF2F8", "#EAF2F8",
    
    # Analysis and integration
    "#E7F4F0", "#F1EBF8", "#EAF2F8", "#17364D"
  ),
  
  fs = c(
    25,
    18, 15, 13, 15, 13, 15, 15, 15,
    18, 15, 13, 15, 13, 15, 15, 15,
    18, 15, 15, 15, 15, 15, 15, 15,
    16, 16, 16, 18
  ),
  
  bold = c(
    TRUE,
    TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE,
    TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE,
    TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE,
    TRUE, TRUE, TRUE, TRUE
  )
)


# ============================================================
# 2. DEFINE ALL CONNECTING SEGMENTS
# ============================================================

lines <- data.frame(
  
  x = c(
    
    # Column 1
    2.8, 2.8, 2.8, 2.8, 2.8, 2.8, 2.8, 2.8,
    
    # Column 2
    8, 8, 8, 8, 8, 8, 8, 8,
    
    # Column 3
    13.2, 13.2, 13.2, 13.2, 13.2, 13.2, 13.2,
    
    # Survey dataset to harmonised spatial dataset
    2.8, 10.48, 10.48,
    
    # Harmonised dataset to geospatial analysis
    13.2,
    
    # Quantitative analysis to integrated interpretation
    2.8, 2.8, 5.65,
    
    # Qualitative analysis to integrated interpretation
    8,
    
    # Geospatial analysis to integrated interpretation
    13.2, 13.2, 10.35
  ),
  
  y = c(
    
    # Column 1
    1.52, 2.27, 2.78, 3.5, 4.02, 4.74, 5.48, 6.39,
    
    # Column 2
    1.52, 2.27, 2.78, 3.5, 4.02, 4.74, 5.48, 6.39,
    
    # Column 3
    1.52, 2.39, 3.12, 3.85, 4.58, 5.31, 6.39,
    
    # Cross-column connection
    6.65, 6.65, 7.225,
    
    # Harmonised dataset to geospatial analysis
    7.5,
    
    # Quantitative integration
    8.45, 8.85, 8.85,
    
    # Qualitative integration
    8.45,
    
    # Geospatial integration
    8.45, 8.85, 8.85
  ),
  
  xend = c(
    
    # Column 1
    2.8, 2.8, 2.8, 2.8, 2.8, 2.8, 2.8, 2.8,
    
    # Column 2
    8, 8, 8, 8, 8, 8, 8, 8,
    
    # Column 3
    13.2, 13.2, 13.2, 13.2, 13.2, 13.2, 13.2,
    
    # Cross-column connection
    10.48, 10.48, 10.75,
    
    # Harmonised dataset to geospatial analysis
    13.2,
    
    # Quantitative integration
    2.8, 5.65, 5.65,
    
    # Qualitative integration
    8,
    
    # Geospatial integration
    13.2, 10.35, 10.35
  ),
  
  yend = c(
    
    # Column 1
    1.75, 2.48, 2.86, 3.72, 4.1, 4.96, 5.75, 7.65,
    
    # Column 2
    1.75, 2.48, 2.86, 3.72, 4.1, 4.96, 5.75, 7.65,
    
    # Column 3
    1.75, 2.48, 3.21, 3.94, 4.67, 5.75, 6.95,
    
    # Cross-column connection
    6.65, 7.225, 7.225,
    
    # Harmonised dataset to geospatial analysis
    7.65,
    
    # Quantitative integration
    8.85, 8.85, 9.1,
    
    # Qualitative integration
    9.1,
    
    # Geospatial integration
    8.85, 8.85, 9.1
  ),
  
  arrow = c(
    
    # Column 1
    TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, TRUE,
    
    # Column 2
    TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, TRUE,
    
    # Column 3
    TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,
    
    # Cross-column connection
    FALSE, FALSE, TRUE,
    
    # Harmonised dataset to geospatial analysis
    TRUE,
    
    # Quantitative integration
    FALSE, FALSE, TRUE,
    
    # Qualitative integration
    TRUE,
    
    # Geospatial integration
    FALSE, FALSE, TRUE
  )
)


# ============================================================
# 3. SEPARATE PLAIN LINES FROM DIRECTIONAL ARROWS
# ============================================================

plain_lines <- subset(lines, arrow == FALSE)

arrow_lines <- subset(lines, arrow == TRUE)


# ============================================================
# 4. INITIALISE PLOT AND DRAW ALL CONNECTORS
# ============================================================

p <- ggplot() +
  
  # Draw connecting lines WITHOUT arrowheads
  geom_segment(
    data = plain_lines,
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend
    ),
    colour = "#8495A3",
    linewidth = 0.55,
    lineend = "round"
  ) +
  
  # Draw connecting lines WITH arrowheads
  geom_segment(
    data = arrow_lines,
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend
    ),
    colour = "#8495A3",
    linewidth = 0.55,
    arrow = grid::arrow(
      length = grid::unit(2.5, "mm"),
      type = "closed",
      ends = "last"
    ),
    lineend = "round"
  )


# ============================================================
# 5. DRAW RECTANGULAR BOXES
# ============================================================

p <- p +
  
  geom_rect(
    data = boxes,
    aes(
      xmin = x,
      xmax = x + w,
      ymin = y,
      ymax = y + h,
      fill = fill,
      colour = edge
    ),
    linewidth = 0.35
  ) +
  
  scale_fill_identity() +
  
  scale_colour_identity()


# ============================================================
# 6. ADD BOX LABELS
# ============================================================

for (i in seq_len(nrow(boxes))) {
  
  b <- boxes[i, ]
  
  p <- p + annotate(
    "text",
    x = b$x + b$w / 2,
    y = b$y + b$h / 2,
    label = b$label,
    size = b$fs / 3.2,
    
    colour = if (b$edge == b$fill) {
      "white"
    } else {
      "#17364D"
    },
    
    fontface = if (b$bold) {
      "bold"
    } else {
      "plain"
    },
    
    lineheight = 0.95
  )
}


# ============================================================
# 7. ADD ABBREVIATION CAPTION
# ============================================================

p <- p + annotate(
  "text",
  x = 8,
  y = 10.15,
  
  label = paste0(
    "Abbreviations: HC, health centre; ",
    "PH, primary hospital; ",
    "IDIs, in-depth interviews; ",
    "KIIs, key informant interviews."
  ),
  
  size = 3.6,
  colour = "#17364D",
  fontface = "italic",
  hjust = 0.5
)


# ============================================================
# 8. FINAL PLOT FORMATTING
# ============================================================

p <- p +
  
  scale_y_reverse(
    limits = c(10.4, 0),
    expand = c(0, 0)
  ) +
  
  scale_x_continuous(
    limits = c(0, 16),
    expand = c(0, 0)
  ) +
  
  coord_fixed() +
  
  theme_void()


# ============================================================
# 9. DISPLAY FINAL FIGURE
# ============================================================

print(p)


# ============================================================
# 10. EXPORT FINAL FIGURE
# ============================================================

# High-resolution PNG
ggsave(
  filename = "study_architecture_final_corrected.png",
  plot = p,
  width = 16,
  height = 10.4,
  dpi = 300,
  bg = "white"
)

# Scalable vector figure
ggsave(
  filename = "study_architecture_final_corrected.svg",
  plot = p,
  width = 16,
  height = 10.4,
  bg = "white"
)
