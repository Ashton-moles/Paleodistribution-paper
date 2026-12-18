############################################################################################################
# 05_metabolic_index.R: Metabolic Index (Phi) for occurrences and for the whole model grid, exported to NetCDF
############################################################################################################
# Needs: 01_data_prep.R run once (cache 02_split). Does NOT need the MaxEnt scripts.
# Run the whole file, or select just one SECTION and run it: every section loads the caches it needs
# at its top, so it works in a fresh R session. See README.md for the run order.
#
# You also need your trait table with one row per taxon and the columns  phylum, Ao, Eo
# Either have a data frame called `Ao_and_Eo` in your session, or save it as Data/Ao_and_Eo.csv
# (write.csv(Ao_and_Eo, "Data/Ao_and_Eo.csv", row.names = FALSE)). Note where the values came from
# (citation, version) before you show this work: they are not created anywhere in these scripts.

# Project folder. If this path is wrong on this computer, either edit it here, or set the working directory
# yourself first (RStudio: Session > Set Working Directory > Choose Directory) and leave this line as is.
project_dir <- "C:/Users/moles/OneDrive - University of Southampton/Paleodistribution paper"
if (dir.exists(project_dir)) setwd(project_dir)
if (!file.exists("R scripts/pipeline/00_setup.R")) {
  stop("Can't find 'R scripts/pipeline/00_setup.R' from the working directory (", getwd(), "). ",
       "Set the working directory to your 'Paleodistribution paper' folder, or edit project_dir above.")
}
source("R scripts/pipeline/00_setup.R")
use_pkgs(c("sf", "dplyr", "tidyverse", "PaleoClimR", "terra", "AquaEnv"))

# Settings used in every section
t_ref   <- 15                                  # degC reference temperature for Phi
# CHANGE 2 (new setting): the Phi value at or above which a phylum counts as able to live in a cell.
# It is used for the "habitable" layers in section 15, and by the threshold predictor in 06_models_phi.R and
# 07_phi_predictor_tests.R. Phi = 1 is the point where oxygen supply just meets RESTING demand, but only if your Ao
# values are on the Deutsch/Penn scale; most animals need a higher critical Phi to stay active. Replace 1 with the
# critical Phi from your source for your taxa. Set to NULL to switch these features off.
phi_crit <- 1
mi_grid <- terra::rast(xmin = -180, xmax = 180, ymin = -90, ymax = 90,
                       resolution = c(1, 1), crs = "EPSG:4326")   # 1 degree grid (your original MI script)

############################################################################################################
# SECTION 13: Functions for seawater pO2 and the Metabolic Index
############################################################################################################
# Reads cache : (none)
# Writes cache: (none; these are just function definitions, so run this section first in a new session)
# UNITS (the chain that can fail silently):
#   cGENIE O2 is mol/kg  ->  pO2_() multiplies by 1e6 to get umol/kg (same unit as the Garcia & Gordon solubility)
#   pO2_() returns uatm  ->  pO2() divides by 1000 to give matm  ->  metabolic_index() divides by 1000 to give atm
# Well-oxygenated surface water should come out near 200 matm; section 14 prints the range so you can check.

# press
press <- function(d, lat)
{
  press <- c()
  for (i in 1:length(d))
  {
    press <- c(press, gauge_p(d=d[[i]], lat=lat[[i]]))
  }
  return(press)
}

# p_corr_pp
p_corr_pp <- function(pp, p, t, species="O2")
{
  nu <- switch(species,
               O2 =mean(c(31.9, 31.9, 32.2, 32.3, 32, 31.7)),      # cm^3/mol (molar volume of O2 here). NB mean(c(...)): the earlier mean(a, b, c) silently returned only the first value
               CO2=mean(c(35.3, 34.4)),
               N2 =mean(c(33.2, 33.2, 33.5)),
               Ar =mean(c(32.3, 32.1)),
               He =mean(c(29.7, 29.7)))
  R  <- 8.314472  # J/(mol*K) = Nm/(mol*K) = kg*m^2/s^2/(mol*K)
  P1 <- 0         # atm = 1.01325 bar = 1.01325*10^5 N/m^2
  T  <- t+273.15  # K
  p  <- p/1.01325 # atm = 1.01325 bar = 1.01325*10^5 N/m^2

  return(exp(-(nu*(P1-p)/(R*T*10)))*pp)
}

# pO2_ multiply o2 by 1,000,000 to get umol from mol
pO2_ <- function(O2, t, S, p)
{
  O2 <- O2 * 1000000
  thet    <- theta(S=S, t=t, p=p)      # deg C
  O2_sat  <- O2sat_new(S=S, t=thet)    # umolO2/kg-soln
  xO2air  <- 0.20946                   # mole fraction: dimensionless

  pO2  <- (O2/O2_sat)*(xO2air*(1-sat_vap_press(S=S, t=thet))*1e6)   # at surface: total pressure = 1 atm
  attr(pO2, "unit") <- "uatm"

  return(pO2)
}

# theta
theta <- function(S, t, p)
{
  PR <- 0                          # reference pressure
  H  <- PR - p                     # pressure differential

  tpar  <- c(0.5, 0.29289322,   1.707106781, 0)
  qpar1 <- c(1,   0.58578644,   3.414213562, 0)
  qpar2 <- c(0,   0.121320344, -4.121320344, 1)

  Q <- 0; XK <- 0
  for (i in 1:4)
  {
    XK <- H*delta_adiabat(S, t, p)

    t  <- t + tpar[[i]]*(XK - Q)
    Q  <- qpar1[[i]]*XK + qpar2[[i]]*Q

    if (!(i==2)) {p  <- p + 0.5*H}
  }
  theta = t + (XK - 2*Q)/6

  attr(theta, "unit") <- "degC"
  return(theta)
}

# delta_adiabat
delta_adiabat <- function(S, t, p)
{
  DS <- S - 35
  p  <- p*10                            # convert bar to dbar

  delta_adiabat <- ((((-2.1687e-16*t + 1.8676e-14)*t - 4.6206e-13)*p + ((2.7759e-12*t - 1.1351e-10)*DS
                                                                        +((-5.4481e-14*t + 8.733e-12)*t - 6.7795e-10)*t + 1.8741e-8))*p
                    +(-4.2393e-8*t + 1.8932e-6)*DS+((6.6228e-10*t - 6.836e-8)*t + 8.5258e-6)*t + 3.5803e-5)

  delta_adiabat <- delta_adiabat*10     # convert /dbar to /bar

  attr(delta_adiabat, "unit") <- "degC/bar"
  return(delta_adiabat)
}

# O2sat_new
O2sat_new <- function(S, t)
{
  #'CALCULATE OXYGEN CONCENTRATION AT SATURATION
  #'Source:  Oxygen solubility in seawater: Better fitting equations.
  #'          Garcia & Gordon (1992) L&O 37: 1307-1312.
  #'Input:       S = Salinity (pss-78)
  #'             T = Temp (deg C)
  #'Output:      Oxygen saturation at one atmosphere (umol/kg).

  #'DEFINE CONSTANTS, ETC FOR SATURATION CALCULATION

  #' The constants used are for units of umol O2/kg.
  T <- t

  A0 = 5.80871
  A1 = 3.20291
  A2 = 4.17887
  A3 = 5.10006
  A4 = -0.0986643
  A5 = 3.80369

  B0 = -0.00701577
  B1 = -0.00770028
  B2 = -0.0113864
  B3 = -0.00951519

  C0 = -0.000000275915

  #'CALCULATE Ts FROM T (deg C):

  TS = log((298.15 - T) / (273.15 + T))

  #'CALCULATE O2 SATURATION in umol/kg:

  A = ((((A5 * TS + A4) * TS + A3) * TS + A2) * TS + A1) * TS + A0
  B = ((B3 * TS + B2) * TS + B1) * TS + B0
  O2sat_new = exp(A + S * (B + S * C0))
}

# sat_vap_press
sat_vap_press <- function(S, t)
{
  T = t + 273.15
  return(exp(24.4543 - (6745.09/T) - 4.8489*log(T/100) - 0.000544*S))
}

# pO2: O2 in mol/kg, S in psu, t in degC, d in m, lat in degrees; returns matm
pO2 <- function(O2, S, t, d, lat)

{

  p   <- press(d=d, lat=lat)

  pO2 <- (p_corr_pp(pp=pO2_(O2=O2, t=t, S=S, p=p), p=p, t=t))/1000

  attr(pO2, "unit") <- "matm"

  return(pO2)

}

# Metabolic index: Phi = Ao * pO2 / exp((-Eo/kB) * (1/T - 1/Tref)); pO2 in matm, t and t_ref in degC
metabolic_index <- function(Ao, pO2, Eo, t, t_ref)
{
  pO2_atm <- pO2 / 1000
  kB = 8.617333262e-5
  t_k <- t + 273.15
  t_ref_k <- t_ref + 273.15

  phi<- Ao * pO2_atm / exp((-Eo / kB) * (1/t_k - 1/t_ref_k))

  return(phi)

}

# ---- CHANGE 1 (new): pO2 and Phi calculated on cGENIE's own grid cells ------------------------------------
# WHAT CHANGED: pO2 and Phi used to be calculated AFTER the model output had been painted onto a regular grid
# (rasterised), grid cell by grid cell, using each regular-grid cell's centre latitude. The two functions below
# calculate them directly on the cGENIE cell tables (one row per model cell, as returned by cGENIE.data()) and
# return a table with the same cell columns, which cGENIE_df_to_raster() can then paint onto any grid.
# WHY:
#  a) The pressure correction now uses each model cell's own latitude (lat.mid), not the latitude of whichever
#     regular-grid cell happens to cover it (up to 5 degrees different on the 10 degree grid the models use).
#  b) Phi becomes an ordinary cell table, so it goes through exactly the same rasterising code as every other
#     variable, at 1 degree (Panoply) or 10 degrees (MaxEnt layers), without being recalculated differently.
#  c) Cells with negative O2 (a model artefact) are removed once, here, instead of in several places.
# HONEST NOTE: painting onto a grid picks the model cell under each grid-cell centre (a lookup, not an average), so
# the numbers change only slightly compared with the old order of operations. Section 16 of 06_models_phi.R prints
# the size of the difference, so you can see it instead of taking this on trust.

cgenie_cell_keys <- c("lon.min", "lon.max", "lat.min", "lat.max")

# O2_df, temp_df, sal_df: cell tables from cGENIE.data() for the same experiment and depth level.
# Returns one row per cell with the cell bounds, lat.mid, O2 (mol/kg), temp (degC), sal (psu) and pO2 (matm).
cgenie_pO2_df <- function(O2_df, temp_df, sal_df, depth_m) {
  keys <- cgenie_cell_keys
  need <- c(keys, "lat.mid", "var")
  for (d in list(O2_df, temp_df, sal_df)) stopifnot(all(need %in% names(d)))
  cells <- O2_df[, c(keys, "lat.mid", "var")];  names(cells)[names(cells) == "var"] <- "O2"
  t_df  <- temp_df[, c(keys, "var")];           names(t_df)[names(t_df) == "var"]   <- "temp"
  s_df  <- sal_df[, c(keys, "var")];            names(s_df)[names(s_df) == "var"]   <- "sal"
  n <- nrow(cells)
  cells <- merge(cells, t_df, by = keys, sort = FALSE)
  cells <- merge(cells, s_df, by = keys, sort = FALSE)
  # If the three tables were not on the same grid the merge would drop or duplicate rows: stop rather than go on
  stopifnot(nrow(cells) == n)
  ok <- !is.na(cells$O2) & !is.na(cells$temp) & !is.na(cells$sal) & cells$O2 >= 0
  cells$pO2 <- NA_real_
  cells$pO2[ok] <- as.numeric(pO2(O2 = cells$O2[ok], S = cells$sal[ok], t = cells$temp[ok],
                                  d = depth_m, lat = cells$lat.mid[ok]))   # O2 stays in mol/kg: pO2_() converts it
  cells
}

# cells: the table from cgenie_pO2_df(). Returns a cell table whose `var` column is Phi for one Ao/Eo pair, so it can
# go straight into cGENIE_df_to_raster(df, value_col = "var", template_rast = <grid>).
cgenie_phi_df <- function(cells, Ao, Eo, t_ref) {
  out <- cells[, cgenie_cell_keys]
  out$var <- metabolic_index(Ao = Ao, pO2 = cells$pO2, Eo = Eo, t = cells$temp, t_ref = t_ref)
  out
}

############################################################################################################
# SECTION 14: Environment at each occurrence, pO2 and Phi for every occurrence (pre and post extinction)
############################################################################################################
# Reads cache : 02_split (epme_data_pre / epme_data_post). Reads the HulseNatGeo2020 folder (slow).
# Writes cache: 05_metabolic_index: mi_pre, mi_post, mi_env_pre, mi_env_post, Ao_and_Eo_averages, depth_m
# Also writes : Data/MI_occurrences_pre.csv, Data/MI_occurrences_post.csv
# Needs section 13 run first in this session (the functions).
# CHANGES vs your original MI script: (1) occurrences come from cache 02_split, so they match the ENM data;
# (2) Ao/Eo are joined to the post-extinction data as well as the pre; (3) depth is read from the model's own
# `zt` instead of being typed in; (4) the extraction loop is the shared process_env_set() from 00_setup.R.

split_env <- new.env()
load_cache("02_split", envir = split_env)
epme_data_pre  <- split_env$epme_data_pre
epme_data_post <- split_env$epme_data_post
rm(split_env)

# Climate model output at depth level 2 (O2, temperature, salinity only)
get_env_list <- function(exp) {
  list(
    O2   = cGENIE.data(var = "ocn_O2",   experiment = exp, depth.level = 2),
    temp = cGENIE.data(var = "ocn_temp", experiment = exp, depth.level = 2),
    sal  = cGENIE.data(var = "ocn_sal",  experiment = exp, depth.level = 2)
  )
}
pre_env_dataset_metabolic_index   <- get_env_list(exp1)
post_env_datasets_metabolic_index <- get_env_list(exp3)

# Depth of level 2 in metres, from the model itself (falls back to 127.552 with a warning)
nc_3d <- file.path(exp1, "biogem", "fields_biogem_3d.nc")
depth_m <- if (file.exists(nc_3d)) {
  nc <- ncdf4::nc_open(nc_3d)
  z <- ncdf4::ncvar_get(nc, "zt"); ncdf4::nc_close(nc)
  z[2]
} else {
  warning("Couldn't find ", nc_3d, "; using depth 127.552 m for level 2.")
  127.552
}
message("Depth of level 2: ", round(depth_m, 3), " m")

# Extract environment to occurrences and build the raster stacks (1 degree grid)
extract_mi_env <- function(env_list, occ) {
  res <- process_env_set(env_list, occ, mi_grid)
  occ <- res$occ %>% filter(!is.na(temp), O2 >= 0)            # remove NAs and negative O2 from points
  stack <- mask_negative_O2(res$stack, env_list$O2, mi_grid)  # and negative-O2 cells from the grid
  list(occ = occ, stack = stack)
}
pre_res  <- extract_mi_env(pre_env_dataset_metabolic_index,   epme_data_pre)
post_res <- extract_mi_env(post_env_datasets_metabolic_index, epme_data_post)
mi_pre  <- pre_res$occ;   mi_env_pre  <- pre_res$stack
mi_post <- post_res$occ;  mi_env_post <- post_res$stack

# Seawater pO2 (matm) for every occurrence. All inputs are vectors, so no mapply is needed.
add_pO2 <- function(df) {
  stopifnot(all(c("O2", "sal", "temp", "paleolat") %in% names(df)))
  df[["depth"]] <- depth_m
  df[["pO2"]] <- as.numeric(pO2(O2 = df[["O2"]], S = df[["sal"]], t = df[["temp"]],
                                d = df[["depth"]], lat = df[["paleolat"]]))
  df
}
mi_pre  <- add_pO2(mi_pre)
mi_post <- add_pO2(mi_post)
message("pO2 range, pre  (matm): ", paste(round(range(mi_pre$pO2,  na.rm = TRUE), 1), collapse = " to "))
message("pO2 range, post (matm): ", paste(round(range(mi_post$pO2, na.rm = TRUE), 1), collapse = " to "))
message("(well-oxygenated surface water should be near 200 matm; values ~1000x off mean a unit slip)")

# Trait table: phylum-averaged Ao and Eo
if (!exists("Ao_and_Eo")) {
  ao_file <- file.path("Data", "Ao_and_Eo.csv")
  if (!file.exists(ao_file)) {
    stop("No `Ao_and_Eo` data frame in this session and no ", ao_file, ". Save your trait table there with ",
         "write.csv(Ao_and_Eo, \"Data/Ao_and_Eo.csv\", row.names = FALSE). Columns needed: phylum, Ao, Eo.",
         call. = FALSE)
  }
  Ao_and_Eo <- read.csv(ao_file)
}
stopifnot(all(c("phylum", "Ao", "Eo") %in% names(Ao_and_Eo)))

Ao_and_Eo_averages <- Ao_and_Eo %>%
  group_by(`phylum`) %>%
  summarise(
    mean_Ao = mean(Ao, na.rm = TRUE),
    mean_Eo = mean(Eo, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )

# Phyla in the occurrences with no trait values get NA Phi; say which
add_phi <- function(df) {
  missing_phyla <- setdiff(unique(df$phylum), Ao_and_Eo_averages$phylum)
  if (length(missing_phyla)) message("No Ao/Eo for phylum: ", paste(missing_phyla, collapse = ", "), " (Phi = NA)")
  n_before <- nrow(df)
  df <- df %>% left_join(Ao_and_Eo_averages %>% select("phylum", mean_Ao, mean_Eo), by = "phylum")
  stopifnot(nrow(df) == n_before)   # a duplicated phylum in the trait table would silently add rows
  df$phi <- metabolic_index(Ao = df$mean_Ao, pO2 = df$pO2, Eo = df$mean_Eo, t = df$temp, t_ref = t_ref)
  df
}
mi_pre  <- add_phi(mi_pre)
mi_post <- add_phi(mi_post)
message("Phi range, pre:  ", paste(signif(range(mi_pre$phi,  na.rm = TRUE), 3), collapse = " to "))
message("Phi range, post: ", paste(signif(range(mi_post$phi, na.rm = TRUE), 3), collapse = " to "))

write.csv(mi_pre,  file.path("Data", "MI_occurrences_pre.csv"),  row.names = FALSE)
write.csv(mi_post, file.path("Data", "MI_occurrences_post.csv"), row.names = FALSE)

save_cache("05_metabolic_index", c("mi_pre", "mi_post", "mi_env_pre", "mi_env_post",
                                   "Ao_and_Eo_averages", "depth_m"))

############################################################################################################
# SECTION 15: Export pO2, temperature and Phi as NetCDF layers for Panoply
############################################################################################################
# Reads cache : 03_climate (the cGENIE cell tables), 05_metabolic_index (Ao/Eo averages and depth)
# Writes      : Data/phi_pre_extinction.nc, Data/phi_post_extinction.nc   (one epoch each, as before)
#               Data/phi_pre_post_combined.nc                              (NEW: both epochs plus change layers)
# Needs section 13 run first in this session (the functions).
# Variables (each file has dimensions lon, lat and depth; depth has one value, the model's level-2 depth):
#   pO2, temp, phi_<phylum> (one per phylum with Ao/Eo), phi_mean_all_phyla, and, if phi_crit is set,
#   phi_habitable_n and phi_habitable_frac. Land and negative-O2 cells are missing (NA).
# In Panoply: open the file, double-click a variable (e.g. phi_Mollusca) and choose "Create Plot".
#
# CHANGES vs the previous version of this section, and why:
#  1. Phi is calculated on the cGENIE cells (cgenie_phi_df in section 13) and then painted onto the 1 degree grid,
#     instead of being calculated from already-painted rasters. WHY: each cell's own latitude is used for the
#     pressure term, and the layers are built by the same code as every other variable (see section 13).
#  2. NEW layers phi_habitable_n and phi_habitable_frac: the number, and fraction, of phyla whose Phi is at or above
#     phi_crit in each cell. WHY: it shows habitat compression directly (where, and for how many groups, oxygen
#     supply stops being enough), which a single Phi map does not. Only written if phi_crit is not NULL.
#  3. NEW file phi_pre_post_combined.nc with an `epoch` dimension (1 = pre, 2 = post). WHY: in Panoply you can
#     flip between the two epochs for the same variable on the same colour scale, instead of opening two files and
#     keeping two colour scales matched by hand.
#  4. NEW <name>_change variables in the combined file (post minus pre). WHY: the change map is the result that
#     matters for the extinction question, and it is easier to read as one layer than as two maps side by side.
#     Cells that are missing in either epoch are missing in the change layer.
# Untested in Panoply itself: check the printed ranges, and that the epoch slider appears. If Panoply does not
# offer the epoch dimension, use the two single-epoch files together with the *_change variables.

load_cache("03_climate")
mi_cache <- new.env()
load_cache("05_metabolic_index", envir = mi_cache)
Ao_and_Eo_averages <- mi_cache$Ao_and_Eo_averages
depth_m            <- mi_cache$depth_m
rm(mi_cache)

traits <- Ao_and_Eo_averages %>% filter(!is.na(mean_Ao), !is.na(mean_Eo))   # phyla with no trait values would give empty layers
phi_var_names <- paste0("phi_", gsub("[^A-Za-z0-9]+", "_", traits$phylum))

# Grid helper: SpatRaster layer -> matrix [lon, lat] with latitude increasing (what NetCDF/Panoply expect)
raster_to_ncmat <- function(r) {
  m <- terra::as.matrix(r, wide = TRUE)   # rows = lat from north to south, columns = lon
  t(m)[, nrow(m):1, drop = FALSE]
}

# Paint one column of a cGENIE cell table onto the 1 degree grid
cells_to_layer <- function(cells, col) {
  d <- cells; d$var <- d[[col]]
  cGENIE_df_to_raster(df = d, value_col = "var", template_rast = mi_grid)
}

# All layers for one epoch, as a named list of SpatRasters
build_epoch_layers <- function(O2_df, temp_df, sal_df, label) {
  cells <- cgenie_pO2_df(O2_df, temp_df, sal_df, depth_m)
  message(label, ": pO2 range (matm) ", paste(round(range(cells$pO2, na.rm = TRUE), 1), collapse = " to "),
          " (near 200 in well-oxygenated water)")
  layers <- list(pO2 = cells_to_layer(cells, "pO2"), temp = cells_to_layer(cells, "temp"))
  for (i in seq_len(nrow(traits))) {
    phi_cells <- cgenie_phi_df(cells, traits$mean_Ao[i], traits$mean_Eo[i], t_ref)
    layers[[phi_var_names[i]]] <- cells_to_layer(phi_cells, "var")
    message("  ", phi_var_names[i], " range: ",
            paste(signif(range(phi_cells$var, na.rm = TRUE), 3), collapse = " to "))
  }
  phi_stack <- terra::rast(layers[phi_var_names])
  # General Metabolic Index: the mean of the phylum layers (each phylum counts equally, NAs ignored)
  layers[["phi_mean_all_phyla"]] <- terra::mean(phi_stack, na.rm = TRUE)
  if (!is.null(phi_crit)) {
    n_valid <- terra::nlyr(phi_stack) - sum(is.na(phi_stack))        # phyla with a Phi value in the cell
    n_ok    <- sum(phi_stack >= phi_crit, na.rm = TRUE)              # of those, how many reach phi_crit
    layers[["phi_habitable_n"]]    <- terra::ifel(n_valid > 0, n_ok, NA)
    layers[["phi_habitable_frac"]] <- terra::ifel(n_valid > 0, n_ok / n_valid, NA)
  }
  layers
}

# Units and long name shown in Panoply for each variable name (also handles the *_change variables)
layer_meta <- function(nm) {
  if (grepl("_change$", nm)) {
    base <- layer_meta(sub("_change$", "", nm))
    return(c(base[1], paste(base[2], "(post minus pre)")))
  }
  switch(nm,
    pO2                = c("matm", "Partial pressure of O2"),
    temp               = c("degC", "Temperature"),
    phi_mean_all_phyla = c("1", "Metabolic index, mean of all phyla"),
    phi_habitable_n    = c("1", paste0("Number of phyla with Phi >= ", phi_crit)),
    phi_habitable_frac = c("1", paste0("Fraction of phyla with Phi >= ", phi_crit)),
    c("1", paste("Metabolic index,", traits$phylum[match(nm, phi_var_names)]))
  )
}

# Write a NetCDF file. `vars` is a named list; each element is a SpatRaster (dimensions lon, lat, depth) or, when
# `epoch_labels` is given, a list of SpatRasters with one per epoch (dimensions lon, lat, depth, epoch).
write_nc_file <- function(vars, filename, epoch_labels = NULL) {
  lon <- terra::xFromCol(mi_grid, 1:terra::ncol(mi_grid))
  lat <- rev(terra::yFromRow(mi_grid, 1:terra::nrow(mi_grid)))
  dim_lon   <- ncdf4::ncdim_def("lon", "degrees_east", lon)
  dim_lat   <- ncdf4::ncdim_def("lat", "degrees_north", lat)
  dim_depth <- ncdf4::ncdim_def("depth", "m", depth_m)
  dim_epoch <- if (!is.null(epoch_labels)) {
    ncdf4::ncdim_def("epoch", "1", seq_along(epoch_labels),
                     longname = paste(seq_along(epoch_labels), epoch_labels, sep = " = ", collapse = "; "))
  }
  ncvars <- lapply(names(vars), function(nm) {
    meta <- layer_meta(nm)
    dims <- if (is.list(vars[[nm]])) list(dim_lon, dim_lat, dim_depth, dim_epoch) else list(dim_lon, dim_lat, dim_depth)
    ncdf4::ncvar_def(nm, meta[1], dims, missval = -9999, longname = meta[2], prec = "float")
  })
  if (file.exists(filename)) file.remove(filename)
  nc <- ncdf4::nc_create(filename, ncvars)
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  for (i in seq_along(vars)) {
    v <- vars[[i]]
    if (is.list(v)) {
      arr <- array(-9999, dim = c(length(lon), length(lat), 1, length(v)))
      for (e in seq_along(v)) {
        m <- raster_to_ncmat(v[[e]]); m[is.na(m)] <- -9999
        arr[, , 1, e] <- m
      }
    } else {
      m <- raster_to_ncmat(v); m[is.na(m)] <- -9999
      arr <- array(m, dim = c(dim(m), 1))
    }
    ncdf4::ncvar_put(nc, ncvars[[i]], arr)
  }
  ncdf4::ncatt_put(nc, "lon",   "axis", "X")
  ncdf4::ncatt_put(nc, "lat",   "axis", "Y")
  ncdf4::ncatt_put(nc, "depth", "axis", "Z")
  ncdf4::ncatt_put(nc, "depth", "positive", "down")
  ncdf4::ncatt_put(nc, 0, "title", "Metabolic Index (Phi) from cGENIE (Hulse et al. 2020), depth level 2")
  ncdf4::ncatt_put(nc, 0, "reference_temperature_degC", t_ref)
  if (!is.null(phi_crit)) ncdf4::ncatt_put(nc, 0, "phi_crit_used_for_habitable_layers", phi_crit)
  ncdf4::ncatt_put(nc, 0, "Conventions", "CF-1.6")
  invisible(filename)
}

pre_layers  <- build_epoch_layers(lvl2_O2_1, lvl2_temp_1, lvl2_sal_1, "pre")
post_layers <- build_epoch_layers(lvl2_O2_3, lvl2_temp_3, lvl2_sal_3, "post")

# One file per epoch (as before)
write_nc_file(pre_layers,  file.path("Data", "phi_pre_extinction.nc"))
write_nc_file(post_layers, file.path("Data", "phi_post_extinction.nc"))

# Combined file: every variable with an epoch dimension, plus <name>_change = post minus pre
combined <- list()
for (nm in names(pre_layers)) combined[[nm]] <- list(pre = pre_layers[[nm]], post = post_layers[[nm]])
for (nm in names(pre_layers)) combined[[paste0(nm, "_change")]] <- post_layers[[nm]] - pre_layers[[nm]]
write_nc_file(combined, file.path("Data", "phi_pre_post_combined.nc"),
              epoch_labels = c("pre-extinction (cGENIE experiment 1)", "post-extinction (cGENIE experiment 3)"))

# Check the combined file reads back with the right variables and dimensions
chk <- ncdf4::nc_open(file.path("Data", "phi_pre_post_combined.nc"))
print(chk)
ncdf4::nc_close(chk)
