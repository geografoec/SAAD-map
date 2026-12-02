# =============================================================================
# SOUTH AMERICAN ARID DIAGONAL (SAAD)
#
# Script 06 - Summary:
# Generates Figure 1 of the manuscript. Panel A represents the ecoregions
# associated with the western and eastern South American dry diagonals,
# following the conceptual framework of Luebert (2021). Panel B represents
# the bivariate distribution of annual precipitation and mean annual
# temperature across South America using WorldClim 2.1 data and a
# continental 5 x 5 quintile classification.
#
# Input data:
# WorldClim 2.1 rasters are expected in:
# inputs/WorldClim2.1_SouthAmerica/
#
# RESOLVE Ecoregions 2017 spatial data are expected in:
# inputs/Ecoregions2017/
#
# Author: Jorge Hurtado-Pidal
# =============================================================================

# -----------------------------------------------------------------------------
# 0. PREPARE ENVIRONMENT
# -----------------------------------------------------------------------------

cat("\014")
rm(list = ls())
graphics.off()

library(sf)
library(terra)
library(ggplot2)
library(ggnewscale)
library(dplyr)

sf_use_s2(FALSE)

terraOptions(memfrac = 0.6)


# -----------------------------------------------------------------------------
# 1. PATHS
# -----------------------------------------------------------------------------

worldclim_dir <- "inputs/WorldClim2.1_SouthAmerica"

ecoregions_dir <- "inputs/Ecoregions2017"

southamerica_file <- "inputs/Limits_SouthAmerica/Sudamerica.shp"


# -----------------------------------------------------------------------------
# 2. LOAD COMMON DATA
# -----------------------------------------------------------------------------

prec <- rast(
  file.path(
    worldclim_dir,
    "WC_prec_SA.tif"
  )
)

tavg <- rast(
  file.path(
    worldclim_dir,
    "WC_tavg_SA.tif"
  )
)

southamerica <- st_read(
  southamerica_file,
  quiet = TRUE
)

if (is.na(st_crs(southamerica))) {
  st_crs(southamerica) <- 4326
}

southamerica <- st_transform(
  southamerica,
  4326
)

southamerica <- st_make_valid(
  southamerica
)

southamerica <- southamerica[
  !st_is_empty(southamerica),
]


# -----------------------------------------------------------------------------
# 3. COMMON CARTOGRAPHIC SETTINGS
# -----------------------------------------------------------------------------

ocean_col <- "#D8E8EA"
land_col <- "#F7F7F7"

x_ticks <- seq(
  -90,
  -40,
  10
)

y_ticks <- seq(
  -50,
  10,
  10
)

grid_col <- adjustcolor(
  "#666666",
  alpha.f = 0.25
)


# Country labels

country_labels <- data.frame(
  name = c(
    "Argentina",
    "Bolivia",
    "Brazil",
    "Chile",
    "Colombia",
    "Ecuador",
    "Guyana",
    "Paraguay",
    "Peru",
    "Suriname",
    "Uruguay",
    "Venezuela"
  ),
  lon = c(
    -64.5,
    -64.5,
    -52.0,
    -71.1,
    -73.5,
    -78.4,
    -59.2,
    -58.5,
    -75.0,
    -55.7,
    -56.0,
    -66.0
  ),
  lat = c(
    -38.0,
    -17.0,
    -10.0,
    -30.5,
    4.4,
    -1.5,
    5.2,
    -23.0,
    -9.5,
    4.3,
    -32.8,
    7.0
  ),
  angle = c(
    0,
    0,
    0,
    90,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0
  )
)


# Ocean labels

ocean_labels <- data.frame(
  name = c(
    "Pacific Ocean",
    "Atlantic Ocean"
  ),
  lon = c(
    -86.0,
    -36.5
  ),
  lat = c(
    -27.0,
    5.0
  ),
  angle = c(
    90,
    90
  )
)


# Coordinate labels

lon_labels <- function(x) {
  ifelse(
    x < 0,
    paste0(abs(x), "°W"),
    ifelse(
      x > 0,
      paste0(x, "°E"),
      "0°"
    )
  )
}

lat_labels <- function(y) {
  ifelse(
    y < 0,
    paste0(abs(y), "°S"),
    ifelse(
      y > 0,
      paste0(y, "°N"),
      "0°"
    )
  )
}


# =============================================================================
# FIGURE 1A — SOUTH AMERICAN DRY-DIAGONAL ECOREGIONS
# =============================================================================


# -----------------------------------------------------------------------------
# 4. LOCATE ECOREGION DATASET
# -----------------------------------------------------------------------------

ecoregion_files <- list.files(
  ecoregions_dir,
  pattern = "\\.(shp|gpkg)$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(ecoregion_files) == 0) {
  stop(
    "No .shp or .gpkg file was found in inputs/Ecoregions2017/."
  )
}

ecoregions_file <- ecoregion_files[1]

message(
  "Ecoregion file used: ",
  basename(ecoregions_file)
)


# -----------------------------------------------------------------------------
# 5. LOAD AND PREPARE ECOREGIONS
# -----------------------------------------------------------------------------

ecoregions <- st_read(
  ecoregions_file,
  quiet = TRUE
)

if (is.na(st_crs(ecoregions))) {
  st_crs(ecoregions) <- 4326
}

ecoregions <- st_transform(
  ecoregions,
  4326
)

ecoregions <- st_make_valid(
  ecoregions
)

ecoregions <- ecoregions[
  !st_is_empty(ecoregions),
]


# -----------------------------------------------------------------------------
# 6. IDENTIFY ECOREGION NAME FIELD
# -----------------------------------------------------------------------------

name_candidates <- c(
  "ECO_NAME",
  "eco_name",
  "ECOREGION",
  "Ecoregion",
  "ECO_NAME_1",
  "ECOREGION_NAME",
  "NAME"
)

name_field <- name_candidates[
  name_candidates %in% names(ecoregions)
][1]

if (length(name_field) == 0 || is.na(name_field)) {
  
  character_fields <- names(
    st_drop_geometry(ecoregions)
  )[
    vapply(
      st_drop_geometry(ecoregions),
      is.character,
      logical(1)
    )
  ]
  
  stop(
    paste0(
      "The ecoregion name field could not be identified automatically. ",
      "Available character fields: ",
      paste(
        character_fields,
        collapse = ", "
      )
    )
  )
}

message(
  "Ecoregion name field used: ",
  name_field
)


# -----------------------------------------------------------------------------
# 7. LIMIT ECOREGIONS TO SOUTH AMERICA
# -----------------------------------------------------------------------------

ecoregions <- st_filter(
  ecoregions,
  southamerica,
  .predicate = st_intersects
)

ecoregions$eco_name <- as.character(
  ecoregions[[name_field]]
)

ecoregions$eco_name_clean <- tolower(
  iconv(
    ecoregions$eco_name,
    from = "",
    to = "ASCII//TRANSLIT"
  )
)


# -----------------------------------------------------------------------------
# 8. INITIALIZE DRY-DIAGONAL CLASSIFICATION
# -----------------------------------------------------------------------------

ecoregions$luebert_region <- NA_character_
ecoregions$luebert_group <- NA_character_


# -----------------------------------------------------------------------------
# 9. WESTERN SAAD
# -----------------------------------------------------------------------------


# 9.1 Peruvian Desert
# RESOLVE equivalent: Sechura desert

idx <- ecoregions$eco_name_clean %in% c(
  "sechura desert",
  "peruvian desert"
)

ecoregions$luebert_region[idx] <- "Peruvian Desert"
ecoregions$luebert_group[idx] <- "Western SAAD"


# 9.2 Atacama Desert

idx <- ecoregions$eco_name_clean %in% c(
  "atacama desert"
)

ecoregions$luebert_region[idx] <- "Atacama Desert"
ecoregions$luebert_group[idx] <- "Western SAAD"


# 9.3 Dry Puna

idx <- ecoregions$eco_name_clean %in% c(
  "central andean dry puna",
  "dry puna"
)

ecoregions$luebert_region[idx] <- "Dry Puna"
ecoregions$luebert_group[idx] <- "Western SAAD"


# 9.4 Prepuna
# RESOLVE does not necessarily contain a unit explicitly named "Prepuna".
# Southern Andean steppe is used as the available spatial approximation.

idx <- ecoregions$eco_name_clean %in% c(
  "prepuna",
  "pre-puna",
  "southern andean steppe"
)

ecoregions$luebert_region[idx] <- "Prepuna"
ecoregions$luebert_group[idx] <- "Western SAAD"


# 9.5 Monte
# Luebert: Monte
# RESOLVE: High Monte + Low Monte

idx <- ecoregions$eco_name_clean %in% c(
  "high monte",
  "low monte"
)

ecoregions$luebert_region[idx] <- "Monte"
ecoregions$luebert_group[idx] <- "Western SAAD"


# 9.6 Patagonia

idx <- ecoregions$eco_name_clean %in% c(
  "patagonian steppe",
  "patagonian grasslands",
  "patagonia"
)

ecoregions$luebert_region[idx] <- "Patagonia"
ecoregions$luebert_group[idx] <- "Western SAAD"


# -----------------------------------------------------------------------------
# 10. EASTERN SAAD
# -----------------------------------------------------------------------------


# 10.1 Caatinga

idx <- grepl(
  "caatinga",
  ecoregions$eco_name_clean
)

ecoregions$luebert_region[idx] <- "Caatinga"
ecoregions$luebert_group[idx] <- "Eastern SAAD"


# 10.2 Cerrado

idx <- grepl(
  "cerrado",
  ecoregions$eco_name_clean
)

ecoregions$luebert_region[idx] <- "Cerrado"
ecoregions$luebert_group[idx] <- "Eastern SAAD"


# 10.3 Chaco

idx <- ecoregions$eco_name_clean %in% c(
  "dry chaco",
  "humid chaco",
  "chaco"
)

ecoregions$luebert_region[idx] <- "Chaco"
ecoregions$luebert_group[idx] <- "Eastern SAAD"


# -----------------------------------------------------------------------------
# 11. FILTER SELECTED ECOREGIONS
# -----------------------------------------------------------------------------

saad_ecoregions <- ecoregions[
  !is.na(ecoregions$luebert_region),
]


# Check selected ecoregions

selection_check <- saad_ecoregions |>
  st_drop_geometry() |>
  select(
    eco_name,
    luebert_region,
    luebert_group
  ) |>
  distinct() |>
  arrange(
    luebert_group,
    luebert_region,
    eco_name
  )

print(selection_check)


# -----------------------------------------------------------------------------
# 12. DISSOLVE POLYGONS BY LUEBERT REGION
# -----------------------------------------------------------------------------

saad_ecoregions <- saad_ecoregions |>
  group_by(
    luebert_group,
    luebert_region
  ) |>
  summarise(
    geometry = st_union(geometry),
    .groups = "drop"
  )


# -----------------------------------------------------------------------------
# 13. SEPARATE WESTERN AND EASTERN SAAD
# -----------------------------------------------------------------------------

western_ecoregions <- saad_ecoregions |>
  filter(
    luebert_group == "Western SAAD"
  )

eastern_ecoregions <- saad_ecoregions |>
  filter(
    luebert_group == "Eastern SAAD"
  )


# -----------------------------------------------------------------------------
# 14. ECOREGION ORDER AND COLOR PALETTES
# -----------------------------------------------------------------------------

western_levels <- c(
  "Peruvian Desert",
  "Atacama Desert",
  "Dry Puna",
  "Prepuna",
  "Monte",
  "Patagonia"
)

eastern_levels <- c(
  "Caatinga",
  "Cerrado",
  "Chaco"
)

western_ecoregions$luebert_region <- factor(
  western_ecoregions$luebert_region,
  levels = western_levels
)

eastern_ecoregions$luebert_region <- factor(
  eastern_ecoregions$luebert_region,
  levels = eastern_levels
)

western_colors <- c(
  "Peruvian Desert" = "#E8D8BC",
  "Atacama Desert" = "#D8BE94",
  "Dry Puna" = "#C8A673",
  "Prepuna" = "#B58C59",
  "Monte" = "#A47545",
  "Patagonia" = "#8C633C"
)

eastern_colors <- c(
  "Caatinga" = "#555555",
  "Cerrado" = "#8F8F8F",
  "Chaco" = "#C4C4C4"
)


# -----------------------------------------------------------------------------
# 15. CREATE FIGURE 1A
# -----------------------------------------------------------------------------

fig1A_map <- ggplot() +
  
  # South America
  geom_sf(
    data = southamerica,
    fill = land_col,
    color = NA
  ) +
  
  # Western SAAD
  geom_sf(
    data = western_ecoregions,
    aes(
      fill = luebert_region
    ),
    color = "#5F5143",
    linewidth = 0.20
  ) +
  
  scale_fill_manual(
    values = western_colors,
    breaks = western_levels,
    name = "Western SAAD",
    drop = FALSE,
    guide = guide_legend(
      title.position = "top",
      title.hjust = 0,
      keywidth = grid::unit(
        0.50,
        "cm"
      ),
      keyheight = grid::unit(
        0.42,
        "cm"
      ),
      order = 1
    )
  ) +
  
  # New fill scale
  ggnewscale::new_scale_fill() +
  
  # Eastern SAAD
  geom_sf(
    data = eastern_ecoregions,
    aes(
      fill = luebert_region
    ),
    color = "#505050",
    linewidth = 0.20
  ) +
  
  scale_fill_manual(
    values = eastern_colors,
    breaks = eastern_levels,
    name = "Eastern SAAD",
    drop = FALSE,
    guide = guide_legend(
      title.position = "top",
      title.hjust = 0,
      keywidth = grid::unit(
        0.50,
        "cm"
      ),
      keyheight = grid::unit(
        0.42,
        "cm"
      ),
      order = 2
    )
  ) +
  
  # Grid
  geom_vline(
    xintercept = x_ticks,
    color = grid_col,
    linewidth = 0.25
  ) +
  
  geom_hline(
    yintercept = y_ticks,
    color = grid_col,
    linewidth = 0.25
  ) +
  
  # National boundaries
  geom_sf(
    data = southamerica,
    fill = NA,
    color = "#3D3D3D",
    linewidth = 0.30
  ) +
  
  # Country labels
  geom_text(
    data = country_labels,
    aes(
      x = lon,
      y = lat,
      label = name,
      angle = angle
    ),
    family = "Arial",
    size = 3,
    color = "#1F1F1F"
  ) +
  
  # Ocean labels
  geom_text(
    data = ocean_labels,
    aes(
      x = lon,
      y = lat,
      label = name,
      angle = angle
    ),
    family = "Arial",
    fontface = "italic",
    size = 3,
    color = "#587885"
  ) +
  
  # Coordinates
  scale_x_continuous(
    breaks = x_ticks,
    labels = lon_labels
  ) +
  
  scale_y_continuous(
    breaks = y_ticks,
    labels = lat_labels
  ) +
  
  coord_sf(
    xlim = c(-90, -31),
    ylim = c(-56.5, 13),
    crs = st_crs(4326),
    datum = st_crs(4326),
    expand = FALSE
  ) +
  
  theme_minimal(
    base_family = "Arial"
  ) +
  
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    panel.background = element_rect(
      fill = ocean_col,
      color = NA
    ),
    
    panel.border = element_rect(
      fill = NA,
      color = "#3D3D3D",
      linewidth = 0.70
    ),
    
    axis.title = element_blank(),
    
    axis.text = element_text(
      size = 8,
      color = "#444444"
    ),
    
    legend.position = c(
      0.77,
      0.21
    ),
    
    legend.box = "vertical",
    
    legend.background = element_rect(
      fill = scales::alpha(
        "white",
        0.94
      ),
      color = "#666666",
      linewidth = 0.30
    ),
    
    legend.box.background = element_rect(
      fill = NA,
      color = NA
    ),
    
    legend.title = element_text(
      size = 8.5,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 7.5
    ),
    
    legend.spacing.y = grid::unit(
      0.05,
      "cm"
    ),
    
    legend.margin = margin(
      5,
      6,
      5,
      6
    ),
    
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    
    plot.margin = margin(
      5,
      5,
      5,
      5
    )
  )


# =============================================================================
# FIGURE 1B — BIVARIATE CLIMATE MAP
# =============================================================================


# -----------------------------------------------------------------------------
# 16. ANNUAL PRECIPITATION AND MEAN ANNUAL TEMPERATURE
# -----------------------------------------------------------------------------

P_annual <- sum(
  prec
)

MAT <- mean(
  tavg
)

names(P_annual) <- "P_annual"
names(MAT) <- "MAT"


# -----------------------------------------------------------------------------
# 17. CONTINENTAL QUINTILE THRESHOLDS
# -----------------------------------------------------------------------------

quintile_probs <- c(
  0.20,
  0.40,
  0.60,
  0.80
)

P_q <- as.numeric(
  global(
    P_annual,
    quantile,
    probs = quintile_probs,
    na.rm = TRUE
  )[1, ]
)

MAT_q <- as.numeric(
  global(
    MAT,
    quantile,
    probs = quintile_probs,
    na.rm = TRUE
  )[1, ]
)


# -----------------------------------------------------------------------------
# 18. REDUCE RESOLUTION FOR VISUALIZATION ONLY
# -----------------------------------------------------------------------------

aggregation_factor <- 4

P_plot <- aggregate(
  P_annual,
  fact = aggregation_factor,
  fun = mean,
  na.rm = TRUE
)

MAT_plot <- aggregate(
  MAT,
  fact = aggregation_factor,
  fun = mean,
  na.rm = TRUE
)


# -----------------------------------------------------------------------------
# 19. CLASSIFY P AND MAT INTO FIVE CATEGORIES
# -----------------------------------------------------------------------------

classify_quintiles <- function(x, q) {
  ifel(
    x <= q[1],
    1,
    ifel(
      x <= q[2],
      2,
      ifel(
        x <= q[3],
        3,
        ifel(
          x <= q[4],
          4,
          5
        )
      )
    )
  )
}

P_class <- classify_quintiles(
  P_plot,
  P_q
)

MAT_class <- classify_quintiles(
  MAT_plot,
  MAT_q
)


# -----------------------------------------------------------------------------
# 20. CREATE THE 25 BIVARIATE COMBINATIONS
# -----------------------------------------------------------------------------

n_classes <- 5

bivar <- P_class +
  (MAT_class - 1) * n_classes

names(bivar) <- "bivar_code"

bivar_df <- as.data.frame(
  bivar,
  xy = TRUE,
  na.rm = TRUE
)

bivar_labels <- unlist(
  lapply(
    1:n_classes,
    function(i) {
      paste0(
        1:n_classes,
        "-",
        i
      )
    }
  )
)

bivar_df$bivar_class <- factor(
  bivar_labels[
    as.integer(
      round(
        bivar_df$bivar_code
      )
    )
  ],
  levels = bivar_labels
)


# -----------------------------------------------------------------------------
# 21. BIVARIATE 5 x 5 COLOR PALETTE
# -----------------------------------------------------------------------------

create_bivariate_palette <- function(
    n = 5,
    low_precip_low_temp = "#E8E8E8",
    high_precip_low_temp = "#5AC8C8",
    low_precip_high_temp = "#BE64AC",
    high_precip_high_temp = "#3B4994"
) {
  
  corners <- lapply(
    c(
      low_precip_low_temp,
      high_precip_low_temp,
      low_precip_high_temp,
      high_precip_high_temp
    ),
    function(col) {
      as.numeric(
        col2rgb(col)
      ) / 255
    }
  )
  
  palette <- character(
    n * n
  )
  
  k <- 1
  
  for (temperature_id in seq_len(n)) {
    
    y <- (
      temperature_id - 1
    ) / (
      n - 1
    )
    
    for (precipitation_id in seq_len(n)) {
      
      x <- (
        precipitation_id - 1
      ) / (
        n - 1
      )
      
      rgb_value <-
        (1 - x) * (1 - y) * corners[[1]] +
        x * (1 - y) * corners[[2]] +
        (1 - x) * y * corners[[3]] +
        x * y * corners[[4]]
      
      palette[k] <- rgb(
        rgb_value[1],
        rgb_value[2],
        rgb_value[3]
      )
      
      k <- k + 1
    }
  }
  
  names(palette) <- unlist(
    lapply(
      1:n,
      function(i) {
        paste0(
          1:n,
          "-",
          i
        )
      }
    )
  )
  
  palette
}

bivar_pal <- create_bivariate_palette(
  n = n_classes
)


# -----------------------------------------------------------------------------
# 22. CREATE FIGURE 1B
# -----------------------------------------------------------------------------

fig1B_map <- ggplot() +
  
  geom_sf(
    data = southamerica,
    fill = land_col,
    color = NA
  ) +
  
  geom_raster(
    data = bivar_df,
    aes(
      x = x,
      y = y,
      fill = bivar_class
    )
  ) +
  
  geom_vline(
    xintercept = x_ticks,
    color = grid_col,
    linewidth = 0.25
  ) +
  
  geom_hline(
    yintercept = y_ticks,
    color = grid_col,
    linewidth = 0.25
  ) +
  
  scale_fill_manual(
    values = bivar_pal,
    guide = "none",
    drop = FALSE
  ) +
  
  geom_sf(
    data = southamerica,
    fill = NA,
    color = "#3D3D3D",
    linewidth = 0.30
  ) +
  
  geom_text(
    data = country_labels,
    aes(
      x = lon,
      y = lat,
      label = name,
      angle = angle
    ),
    family = "Arial",
    size = 3,
    color = "#1F1F1F"
  ) +
  
  geom_text(
    data = ocean_labels,
    aes(
      x = lon,
      y = lat,
      label = name,
      angle = angle
    ),
    family = "Arial",
    fontface = "italic",
    size = 3,
    color = "#587885"
  ) +
  
  scale_x_continuous(
    breaks = x_ticks,
    labels = lon_labels
  ) +
  
  scale_y_continuous(
    breaks = y_ticks,
    labels = lat_labels
  ) +
  
  coord_sf(
    xlim = c(-90, -31),
    ylim = c(-56.5, 13),
    crs = st_crs(4326),
    datum = st_crs(4326),
    expand = FALSE
  ) +
  
  theme_minimal(
    base_family = "Arial"
  ) +
  
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    panel.background = element_rect(
      fill = ocean_col,
      color = NA
    ),
    
    panel.border = element_rect(
      fill = NA,
      color = "#3D3D3D",
      linewidth = 0.70
    ),
    
    axis.title = element_blank(),
    
    axis.text = element_text(
      size = 8,
      color = "#444444"
    ),
    
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    
    plot.margin = margin(
      5,
      5,
      5,
      5
    )
  )


# -----------------------------------------------------------------------------
# 23. CREATE BIVARIATE LEGEND
# -----------------------------------------------------------------------------

legend_df <- expand.grid(
  P_class = 1:n_classes,
  MAT_class = 1:n_classes
)

legend_df$bivar_class <- factor(
  paste0(
    legend_df$P_class,
    "-",
    legend_df$MAT_class
  ),
  levels = names(
    bivar_pal
  )
)

class_labels <- c(
  "Very\nlow",
  "Low",
  "Medium",
  "High",
  "Very\nhigh"
)

fig1B_legend <- ggplot(
  legend_df,
  aes(
    x = P_class,
    y = MAT_class,
    fill = bivar_class
  )
) +
  
  geom_tile(
    color = "white",
    linewidth = 0.35
  ) +
  
  scale_fill_manual(
    values = bivar_pal,
    guide = "none",
    drop = FALSE
  ) +
  
  scale_x_continuous(
    breaks = 1:n_classes,
    labels = class_labels,
    expand = c(
      0,
      0
    )
  ) +
  
  scale_y_continuous(
    breaks = 1:n_classes,
    labels = class_labels,
    expand = c(
      0,
      0
    )
  ) +
  
  labs(
    x = "Annual precipitation",
    y = "Mean annual temperature"
  ) +
  
  coord_fixed(
    clip = "off"
  ) +
  
  theme_minimal(
    base_family = "Arial"
  ) +
  
  theme(
    panel.grid = element_blank(),
    
    axis.title.x = element_text(
      size = 9,
      face = "bold",
      margin = margin(
        t = 7
      )
    ),
    
    axis.title.y = element_text(
      size = 9,
      face = "bold",
      margin = margin(
        r = 7
      )
    ),
    
    axis.text = element_text(
      size = 7.5,
      color = "#333333"
    ),
    
    axis.ticks = element_blank(),
    
    panel.border = element_rect(
      fill = NA,
      color = "#555555",
      linewidth = 0.40
    ),
    
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    
    plot.margin = margin(
      15,
      20,
      20,
      20
    )
  )


# -----------------------------------------------------------------------------
# 24. DISPLAY FIGURE COMPONENTS
# -----------------------------------------------------------------------------

print(fig1A_map)

print(fig1B_map)

print(fig1B_legend)

