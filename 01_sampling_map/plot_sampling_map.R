library(tidyverse)
library(sf)
library(ggspatial)
library(geodata)
library(patchwork)

# ==============================================================================
# 1. Prepare basemap data.
# ==============================================================================

# A. Main map using GADM boundaries.
my_path <- Sys.getenv("MAP_CACHE_DIR", "map_cache")
# Create the basemap cache directory if needed.
if (!dir.exists(my_path)) dir.create(my_path, recursive = TRUE)

# Download or read GADM boundaries.
china_provinces <- gadm(country = "CHN", level = 1, path = my_path)
china_gadm_sf <- st_as_sf(china_provinces)

# B. GeoJSON inset including the South China Sea.
local_json_file <- file.path(my_path, "china_geojson_full.rds")

if (file.exists(local_json_file)) {
  china_inset_sf <- readRDS(local_json_file)
} else {
  # Download if there is no cached copy.
  china_inset_sf <- st_read("https://geojson.cn/api/china/1.6.3/china.json", quiet = TRUE)
  saveRDS(china_inset_sf, local_json_file)
}

# ==============================================================================
# 2. Read and prepare the sampling data.
# ==============================================================================
setwd(Sys.getenv("SAMPLING_MAP_DIR", "."))

data_csv <- read_csv("map.csv") 

# Identify longitude and latitude columns by name.
lon_col <- names(data_csv)[grep("^long", tolower(names(data_csv)))]
lat_col <- names(data_csv)[grep("^lat", tolower(names(data_csv)))]

data_sf <- data_csv %>%
  st_as_sf(coords = c(lon_col, lat_col), crs = 4326) %>%
  mutate(Sample_Group = str_extract(ID, "^[A-Z]+"))

# ==============================================================================
# 3. Set sampling group colors and symbols.
# ==============================================================================
all_groups <- unique(data_sf$Sample_Group)
n_groups <- length(all_groups)

color_palette <- c("blue", "cyan", "darkgreen", "orange", "purple", "brown", "red", "pink", "darkblue", "gray50")
shape_palette <- c(16, 17, 15, 18, 1, 2, 0, 5, 6, 13)

if (n_groups > length(color_palette)) warning("The color palette is too short for the sampling groups.")

group_colors <- setNames(color_palette[1:n_groups], all_groups)
group_shapes <- setNames(shape_palette[1:n_groups], all_groups)

# ==============================================================================
# 4. Set the map extent.
# ==============================================================================
bbox <- st_bbox(data_sf)

# Expand the extent beyond the sampling locations.
# Larger margins display more of the surrounding region.
# Adjust the margins to change the visible extent.
expand_lon <- 4  # Expand by 4 degrees of longitude on either side.
expand_lat <- 3  # Expand by 3 degrees of latitude on either side.

xlim_focus <- c(bbox["xmin"] - expand_lon, bbox["xmax"] + expand_lon)
ylim_focus <- c(bbox["ymin"] - expand_lat, bbox["ymax"] + expand_lat)

# ==============================================================================
# 5. Draw the main map with GADM data.
# ==============================================================================
p_main <- ggplot() +
  # GADM basemap
  geom_sf(data = china_gadm_sf, fill = "seashell", color = "darkgray", linewidth = 0.3) +
  
  # Sampling locations
  geom_sf(data = data_sf, 
          aes(color = Sample_Group, shape = Sample_Group), 
          size = 4, stroke = 1.5,
          alpha = 1) +
  
  # Focus on the sampling region.
  coord_sf(xlim = xlim_focus, ylim = ylim_focus, expand = FALSE) +
  
  # Map colors and symbols.
  scale_color_manual(values = group_colors) +
  scale_shape_manual(values = group_shapes) +
  
  # Labels and theme
  labs(title = "Sampling Site Map",
       x = "Longitude", y = "Latitude",
       color = "Sampling Site",
       shape = "Sampling Site") +
  
  theme_bw() + 
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.background = element_rect(fill = "azure1"),  # Ocean background color
    legend.position = c(0.02, 0.98),  # Legend in the upper-left corner
    legend.justification = c(0, 1),
    legend.background = element_rect(fill="white", color="black", linewidth=0.2)
  ) +
  
  # North arrow and scale bar
  annotation_north_arrow(location = "tr", style = north_arrow_fancy_orienteering) +
  annotation_scale(location = "bl", unit_category = "metric", width_hint = 0.2)

# ==============================================================================
# 6. Draw the inset using the GeoJSON extent.
# ==============================================================================
p_inset <- ggplot() +
  # China basemap from GeoJSON.
  geom_sf(data = china_inset_sf, fill = "white", color = "gray40", linewidth = 0.1) +
  
  # Show the main-map extent as a red outline.
  geom_rect(aes(xmin = xlim_focus[1], xmax = xlim_focus[2], 
                ymin = ylim_focus[1], ymax = ylim_focus[2]),
            fill = NA, color = "red", linewidth = 0.8) +
  
  # Hide inset axes and use the default sf extent.
  theme_void() + 
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    plot.background = element_rect(fill = "white", color = NA)  # Use an opaque white background.
  )

# ==============================================================================
# 7. Assemble and display the map.
# ==============================================================================
# Inset position is left, bottom, right and top on a 0 to 1 scale.
final_plot <- p_main + 
  inset_element(p_inset, left = 0.65, bottom = 0.02, right = 0.99, top = 0.45, align_to = 'panel')

print(final_plot)

# ggsave("Final_Map_Combination.jpg", final_plot, width = 10, height = 7)
