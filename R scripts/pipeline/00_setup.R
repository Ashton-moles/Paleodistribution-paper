############################################################################################################
# 00_setup.R: shared by every script in this folder. Sourced automatically; you never need to run it yourself.
############################################################################################################
# Contains: package loading helper, cache helpers, project constants and the helper functions that were
# defined part-way through the original paleo_distribution_script.R.
# It deliberately attaches NO packages itself; each script calls use_pkgs() with what it needs.

# ---- Package loading ------------------------------------------------------------------------------------
# Canonical attach order = the order of the library() calls in the original script. use_pkgs() always
# re-attaches in this order, so function masking (e.g. dplyr::select vs raster::select, terra::mask vs
# raster::mask) is the same in every script, whatever you ran earlier in the session.
.pkg_order <- c("rayshader", "tidyr", "here", "broom", "FSA", "cowplot", "exactRankTests", "ggtext",
                "gridGraphics", "sf", "dismo", "ggpubr", "maps", "raster", "installr", "ggpattern", "rJava",
                "disdat", "SDMtune", "ggplot2", "paletteer", "dplyr", "rnaturalearth", "rnaturalearthdata",
                "rgplates", "tidyverse", "palaeoverse", "Cairo", "PaleoClimR", "sp", "RNetCDF", "stars",
                "terra", "virtualspecies", "ggridges", "forcats", "patchwork", "magick", "corrplot",
                "AquaEnv", "pals")

.attached_pkgs <- function() .pkg_order[paste0("package:", .pkg_order) %in% search()]

use_pkgs <- function(pkgs) {
  want    <- unique(c(pkgs, .attached_pkgs()))
  unknown <- setdiff(want, .pkg_order)
  ordered <- c(.pkg_order[.pkg_order %in% want], unknown)
  missing <- ordered[!vapply(ordered, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Package(s) not installed: ", paste(missing, collapse = ", "),
         ". Run install_project_packages() once first (defined in 00_setup.R).", call. = FALSE)
  }
  # Detach the most recently attached first, so a package is never detached while one that depends on it
  # (e.g. sp, which dismo needs) is still attached. Anything that still can't be detached just stays attached.
  att <- .attached_pkgs()
  att <- att[order(match(paste0("package:", att), search()))]
  for (p in att) {
    tryCatch(suppressWarnings(detach(paste0("package:", p), character.only = TRUE, unload = FALSE)),
             error = function(e) NULL)
  }
  for (p in ordered) suppressPackageStartupMessages(library(p, character.only = TRUE))
  invisible(ordered)
}

# ---- Output folders (same names as the original script, including its capitalisation) ---------------------
for (d in c("Plots", "Statistics", "Data", "ENM_prediction_plots_pre", "response_curves_pre",
            "ENM_prediction_plots_post", "Response_curves_post")) {
  dir.create(d, showWarnings = FALSE)
}
dir.create(file.path("Data", "cache"), showWarnings = FALSE, recursive = TRUE)

# ---- Cache helpers ---------------------------------------------------------------------------------------
# Each script saves what later scripts need into Data/cache/<name>.rds and loads what it needs at the top.
# Loading a cache overwrites same-named objects in your session, so every script starts from a clean state.
# terra rasters cannot be saved directly, so they are wrapped on save and unwrapped on load.
cache_path <- function(name) file.path("Data", "cache", paste0(name, ".rds"))

save_cache <- function(name, objects, envir = parent.frame()) {
  absent <- objects[!vapply(objects, exists, logical(1), envir = envir, inherits = FALSE)]
  if (length(absent)) {
    stop("Cannot save cache '", name, "'; object(s) not found: ", paste(absent, collapse = ", "), call. = FALSE)
  }
  objs <- mget(objects, envir = envir)
  objs <- lapply(objs, function(o) if (inherits(o, "SpatRaster")) terra::wrap(o) else o)
  saveRDS(objs, cache_path(name))
  message("Saved cache '", name, "': ", paste(objects, collapse = ", "))
  invisible(TRUE)
}

load_cache <- function(name, envir = parent.frame()) {
  p <- cache_path(name)
  if (!file.exists(p)) {
    stop("Cache '", name, "' not found (", p, "). Run the script that creates it first; see README.md.",
         call. = FALSE)
  }
  objs <- readRDS(p)
  objs <- lapply(objs, function(o) if (inherits(o, "PackedSpatRaster")) terra::unwrap(o) else o)
  list2env(objs, envir = envir)
  message("Loaded cache '", name, "': ", paste(names(objs), collapse = ", "))
  invisible(names(objs))
}

list_caches <- function() {
  f <- list.files(file.path("Data", "cache"), pattern = "\\.rds$", full.names = TRUE)
  data.frame(cache = sub("\\.rds$", "", basename(f)), modified = file.mtime(f),
             size_MB = round(file.size(f) / 1e6, 2), row.names = NULL)
}

# ---- One-off install (NOT run automatically) -------------------------------------------------------------
# Run install_project_packages() once in a fresh session (or after reinstalling R).
# The original script ran ~25 install.packages() calls and a forced GitHub reinstall of PaleoClimR on every
# run; that is what made starting up slow.
install_project_packages <- function() {
  cran_pkgs <- c(
    "tidyverse", "tidyr", "dplyr", "ggplot2", "forcats", "here", "broom", "patchwork", "paletteer", "pals",
    "sf", "sp", "terra", "raster", "maps", "rnaturalearth", "rnaturalearthdata",
    "dismo", "rJava", "virtualspecies", "corrplot",
    "FSA", "exactRankTests", "ggpattern",
    "palaeoverse", "rgplates", "AquaEnv", "devtools"
  )
  # Loaded in the original script but not used by any code in it; install only if you want them:
  optional_pkgs <- c("rayshader", "disdat", "SDMtune", "ggridges", "ggpubr", "ggtext", "gridGraphics",
                     "cowplot", "magick", "Cairo", "RNetCDF", "stars", "installr")

  to_install <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(to_install)) install.packages(to_install) else message("All CRAN packages already installed.")

  # PaleoClimR comes from GitHub. Add force = TRUE only if you want to update it.
  if (!requireNamespace("PaleoClimR", quietly = TRUE)) {
    devtools::install_github("richardstockey/PaleoClimR")
  }

  # install.packages(optional_pkgs)   # uncomment if needed
  # Note: the original script also called install.packages("Rtools"); that is not an R package (Rtools is a
  # Windows program from CRAN's website), so it is left out.
}

# ---- Constants (originally defined part-way through the script) -------------------------------------------
# Climate model experiments
exp1 <- "HulseNatGeo2020/HulseNatGeo2020/01_endPermian_background_02.5CO2_1.00PO4_Tmp_98sink_sulfE6"
exp2 <- "HulseNatGeo2020/HulseNatGeo2020/02_StartWarming_07.5CO2_1.50PO4_Tmp_98sink_sulfE6"
exp3 <- "HulseNatGeo2020/HulseNatGeo2020/03_MainExtinction_20.0CO2_2.00PO4_Tmp_98sink_sulfE6"

tolerate_dist <- 5

# Rasterise template (needs terra at run time; uses terra:: so nothing has to be attached here)
template_rast <- terra::rast(
  xmin = -180, xmax = 180,
  ymin = -90, ymax = 90,
  resolution = c(10, 10),
  crs = "EPSG:4326"
)

# ---- Helper functions (unchanged from the original script) -----------------------------------------------
# These need dplyr, sf and terra attached in the script that calls them.

nearest_ocean_extractor <- function(var_df, max_dist = 5) { 
  function(fossil_lon, fossil_lat) {
    
    if (is.na(fossil_lon) || is.na(fossil_lat)) {
      return(NA_real_)
    }
    distances <- sqrt(
      (var_df$lon.mid - fossil_lon)^2 +
        (var_df$lat.mid - fossil_lat)^2
    )
    valid_cells <- !is.na(var_df$var)
    
    if (!any(valid_cells)) {
      return(NA_real_)
    }
    min_dist <- min(distances[valid_cells])
    
    if (min_dist > max_dist) {
      return(NA_real_)
    }
    valid_values <- var_df$var[valid_cells]
    valid_values[which.min(distances[valid_cells])]
  }
}

cGENIE_df_to_raster  <- function(
    df,
    template_rast,
    value_col = "var",
    lon_min = "lon.min",
    lon_max = "lon.max", 
    lat_min = "lat.min",
    lat_max = "lat.max",
    drop_na = FALSE,
    raster_fun = "mean"
) {
  
  stopifnot(
    all(c(value_col, lon_min, lon_max, lat_min, lat_max) %in% names(df))
  )
  
  if (drop_na) {
    df <- df |> filter(!is.na(.data[[value_col]]))
  }
  
  sf_cells <- df |>
    rowwise() |>
    mutate(
      geometry = list(st_polygon(list(matrix(
        c(.data[[lon_min]], .data[[lat_min]],
          .data[[lon_max]], .data[[lat_min]],
          .data[[lon_max]], .data[[lat_max]],
          .data[[lon_min]], .data[[lat_max]],
          .data[[lon_min]], .data[[lat_min]]),
        ncol = 2,
        byrow = TRUE
      ))))
    ) |>
    ungroup() |>
    st_as_sf(crs = 4326)
  
  r <- rasterize(
    vect(sf_cells),
    template_rast,
    field = value_col,
    fun = raster_fun,
    touches = FALSE
  )
}

# Mask cells with negative O2 out of a raster stack
mask_negative_O2 <- function(r_stack, O2_df, template) {
  O2_rast <- cGENIE_df_to_raster(df = O2_df, value_col = "var", template_rast = template)
  mask(r_stack, ifel(O2_rast >= 0, 1, NA))
}

process_env_set <- function(env_list, occ_data, template) {
  # Extract values to occurrences
  for (var_name in names(env_list)) {
    extractor <- nearest_ocean_extractor(env_list[[var_name]], max_dist = tolerate_dist)
    occ_data[[var_name]] <- sapply(1:nrow(occ_data), function(i) {
      extractor(occ_data$paleolng[i], occ_data$paleolat[i])
    })
  }
  
  # Filter NAs 
  first_var <- names(env_list)[1]
  occ_data <- occ_data %>% filter(!is.na(!!sym(first_var)))
  
  # Create Raster Stack
  r_list <- lapply(env_list, function(df) {
    cGENIE_df_to_raster(df = df, value_col = "var", template_rast = template)
  })
  r_stack <- rast(r_list)
  r_stack <- mask(r_stack, sum(r_stack))
  
  return(list(occ = occ_data, stack = r_stack))
}
