############################################################################################################
# 01_data_prep.R: clean the fossil data, load the climate model, extract the environment
############################################################################################################
# Sections: 01 clean + paleorotate | 02 split pre/post | 03 load cGENIE (slow) | 04 extract environment (slow)
# Run the whole file, or select just one SECTION and run it: every section loads the caches it needs
# at its top, so it works in a fresh R session. See README.md for the run order.

# Project folder. If this path is wrong on this computer, either edit it here, or set the working directory
# yourself first (RStudio: Session > Set Working Directory > Choose Directory) and leave this line as is.
project_dir <- "C:/Users/moles/OneDrive - University of Southampton/Paleodistribution paper"
if (dir.exists(project_dir)) setwd(project_dir)
if (!file.exists("R scripts/pipeline/00_setup.R")) {
  stop("Can't find 'R scripts/pipeline/00_setup.R' from the working directory (", getwd(), "). ",
       "Set the working directory to your 'Paleodistribution paper' folder, or edit project_dir above.")
}
source("R scripts/pipeline/00_setup.R")
use_pkgs(c("here", "dplyr", "palaeoverse", "PaleoClimR", "sf", "terra"))

############################################################################################################
# SECTION 01: Load fossil data, paleorotate, clean categories
############################################################################################################
# Reads cache : (none; reads data/example_epme_cleaned_binned.RData)
# Writes cache: 01_clean: epme_data

# Load data
load("data/example_epme_cleaned_binned.RData")

################################################################################
# Adding new columns and cleaning existing ones
################################################################################

# Add age column
stage_ages <- c(
  "48" = 264.28, 
  "49" = 259.51,   
  "50" = 254.14,  
  "51" = 251.90, 
  "52" = 251.2,  
  "53" = 247.2,  
  "54" = 242
  )

epme_data$age <- stage_ages[as.character(epme_data$stg)]

# Paleorotate data using PALEOMAP model
epme_data <- palaeorotate(
  occdf = epme_data,
  lng = "lng",
  lat = "lat",
  age = "age",
  model = "PALEOMAP",
  method = "point",
  uncertainty = FALSE,
  round = 1
)

# Delete old paleocords and rename columns
epme_data <- epme_data[,-46:-47]
epme_data <- rename(epme_data, paleolat = p_lat)
epme_data <- rename(epme_data, paleolng = p_lng)
epme_data <- rename(epme_data, species = accepted_name)

# Get rid of terrestrial taxa
epme_data <- epme_data %>% filter(!taxon_environment %in% c("freshwater","terrestrial", "brackish,freshwater,terrestrial", ""))

# Cleaning diets
epme_data <- epme_data %>% 
  mutate(diet = case_when(diet == "" ~ "unknown", is.na(diet) ~ "unknown",
 
diet %in% c("microcarnivore, carnivore",
             "durophage, carnivore",
             "microcarnivore",
             "carnivore, piscivore",
             "microcarnivore, photosymbiotic",
             "carnivore, detritivore") ~ "carnivore",
 
 diet %in% c("detritivore, suspension feeder",
             "suspension feeder, carnivore",
             "suspension feeder, photosymbiotic",
             "carnivore, suspension feeder",
             "suspension feeder, detritivore",
             "deposit feeder, suspension feeder",
             "photosymbiotic, suspension feeder") ~ "suspension feeder",
                                                   
 diet %in% c("detritivore, grazer",
             "grazer, deposit feeder",
             "grazer, detritivore",
             "grazer, photosymbiotic") ~ "grazer",
 
 diet %in% c("browser, omnivore",
             "omnivore, grazer",
             "grazer, omnivore") ~ "omnivore",
 
 diet %in% c("deposit feeder, chemosymbiotic") ~ "deposit feeder",
 
 diet %in% c("chemosymbiotic",
             "parasite",
             "durophage",
             "coprophage",
             "detritivore",
             "herbivore",
             "grazer",
             "deposit feeder") ~ "other",
 
 TRUE ~ diet))


# Cleaning vision
epme_data <- epme_data %>% mutate(vision = case_when(vision == "" ~ "unknown",
                                                     is.na(vision) ~ "unknown",
                                                     TRUE ~ vision))



# Cleaning life habits
epme_data <- epme_data %>% 
  mutate(life_habit = case_when(
    life_habit == "" ~ "unknown",
    is.na(life_habit) ~ "unknown",
    life_habit %in% c("low-level epifaunal", 
                      "intermediate-level epifaunal", 
                      "upper-level epifaunal", 
                      "epifaunal, gregarious",
                      "epifaunal, solitary, polymorph, depth=surface",
                      "intermediate-level epifaunal, colonial, clonal",
                      "epifaunal, colonial, clonal",
                      "epifaunal, gregarious, clonal") ~ "epifaunal",
    
    life_habit %in% c("deep infaunal", 
                      "semi-infaunal", 
                      "shallow infaunal") ~ "infaunal",
    
    life_habit == "nektobenthic, solitary" ~ "nektobenthic",
    
    life_habit %in% c("solitary", "amphibious", "aquatic", "boring", "colonial, clonal", "planktonic") ~ "other",
    
    TRUE ~ life_habit
    
  ))

# Clean motility
epme_data <- epme_data %>% mutate(motility = recode(motility,
                                                    "stationary, attached" = "stationary",
                                                    "stationary, attached, epibiont" = "stationary",
                                                    "fast-moving" = "actively mobile",
                                                    "slow-moving" = "actively mobile",
                                                    "facultatively mobile, attached" = "facultatively mobile",
                                                    "facultatively mobile, epibiont" = "epibiont",
                                                    "passively mobile, epibiont" = "epibiont"))

epme_data <- epme_data %>%
  filter(motility != "" & !is.na(motility))

write.csv(epme_data, here("Data", "epme_data.csv"))

save_cache("01_clean", "epme_data")

############################################################################################################
# SECTION 02: Split into pre/post, survivors, extinct, originators
############################################################################################################
# Reads cache : 01_clean
# Writes cache: 02_split: epme_data (filtered), epme_data_pre/post, global_* sets, colintest copies

load_cache("01_clean")

################################################################################
# Seperating the data 
################################################################################

epme_data <- epme_data %>% 
  filter(!is.na(paleolat))

# Filter for distinct locations
epme_data <- epme_data %>% 
  distinct(genus, paleolng, paleolat, stg, .keep_all = TRUE)

# pre and post
epme_data_pre <- epme_data %>% filter(stg <= 51)
epme_data_post <- epme_data %>% filter(stg > 51)

# Separately list genera who were found before the extinction event and after
global_preextinction <- unique(epme_data$genus[epme_data$stg <= 51])
global_postextinction <- unique(epme_data$genus[epme_data$stg > 51])

# Find genera who survived and seperate to pre/post
global_survivors <- intersect(global_preextinction, global_postextinction)
global_survivor_epme_data <- epme_data %>% filter(genus %in% global_survivors)
global_survivor_epme_data_pre <- global_survivor_epme_data %>% filter(stg <= 51)
global_survivor_epme_data_post <- global_survivor_epme_data %>% filter(stg > 51)


# Find genera that went extinct
global_dead_vect <- setdiff(global_preextinction, global_survivors)
global_dead <- epme_data %>% filter(genus %in% global_dead_vect)

# Find genera that only occurred after the extinction event
global_originators_vect <- setdiff(global_postextinction, global_preextinction)
global_originators <- epme_data %>% filter(genus %in% global_originators_vect)

# Create seperate df for coliniarity tests with all variables
epme_data_pre_colintest <- epme_data_pre
epme_data_post_colintest_post <- epme_data_post

save_cache("02_split", c(
  "epme_data", "epme_data_pre", "epme_data_post",
  "global_preextinction", "global_postextinction", "global_survivors",
  "global_survivor_epme_data", "global_survivor_epme_data_pre", "global_survivor_epme_data_post",
  "global_dead_vect", "global_dead", "global_originators_vect", "global_originators",
  "epme_data_pre_colintest", "epme_data_post_colintest_post"
))

############################################################################################################
# SECTION 03: Load cGENIE climate model output (slow step) and build the variable lists
############################################################################################################
# Reads cache : (none; reads the HulseNatGeo2020 folder)
# Writes cache: 03_climate: all lvl2_* data frames + the env_datasets* lists

########################################################################################################
# Paleoclimate data
########################################################################################################

# Load environmental data for experiment 1 (pre extinciton)
lvl2_O2_1 <- cGENIE.data(var = "ocn_O2", experiment = exp1, depth.level = 2)
lvl2_temp_1 <- cGENIE.data(var = "ocn_temp", experiment = exp1, depth.level = 2)
lvl2_H2S_1 <- cGENIE.data(var = "ocn_H2S", experiment = exp1, depth.level = 2)
lvl2_pH_1 <- cGENIE.data(var = "misc_pH", experiment = exp1, depth.level = 2)
lvl2_sal_1 <- cGENIE.data(var = "ocn_sal", experiment = exp1, depth.level = 2)
lvl2_Ca_1 <- cGENIE.data(var = "ocn_Ca", experiment = exp1, depth.level = 2)
lvl2_ALK_1 <- cGENIE.data(var = "ocn_ALK", experiment = exp1, depth.level = 2)
lvl2_DIC_1 <- cGENIE.data(var = "ocn_DIC", experiment = exp1, depth.level = 2)
lvl2_Fe_1 <- cGENIE.data(var = "ocn_Fe", experiment = exp1, depth.level = 2)
lvl2_Mg_1 <- cGENIE.data(var = "ocn_Mg", experiment = exp1, depth.level = 2)
lvl2_PO4_1 <- cGENIE.data(var = "ocn_PO4", experiment = exp1, depth.level = 2)
lvl2_SO4_1 <- cGENIE.data(var = "ocn_SO4", experiment = exp1, depth.level = 2)
lvl2_L_1 <- cGENIE.data(var = "ocn_L", experiment = exp1, depth.level = 2)
lvl2_FeL_1 <- cGENIE.data(var = "ocn_FeL", experiment = exp1, depth.level = 2)
lvl2_DOM_1 <- cGENIE.data(var = "ocn_DOM_C", experiment = exp1, depth.level = 2)
lvl2_POC_1 <- cGENIE.data(var = "bio_fparttot_POC", experiment = exp1, depth.level = 2)

# Load environmental data for experiment 3 (post extinction)
lvl2_O2_3 <- cGENIE.data(var = "ocn_O2", experiment = exp3, depth.level = 2)
lvl2_temp_3 <- cGENIE.data(var = "ocn_temp", experiment = exp3, depth.level = 2)
lvl2_H2S_3 <- cGENIE.data(var = "ocn_H2S", experiment = exp3, depth.level = 2)
lvl2_pH_3 <- cGENIE.data(var = "misc_pH", experiment = exp3, depth.level = 2)
lvl2_sal_3 <- cGENIE.data(var = "ocn_sal", experiment = exp3, depth.level = 2)
lvl2_Ca_3 <- cGENIE.data(var = "ocn_Ca", experiment = exp3, depth.level = 2)
lvl2_ALK_3 <- cGENIE.data(var = "ocn_ALK", experiment = exp3, depth.level = 2)
lvl2_DIC_3 <- cGENIE.data(var = "ocn_DIC", experiment = exp3, depth.level = 2)
lvl2_Fe_3 <- cGENIE.data(var = "ocn_Fe", experiment = exp3, depth.level = 2)
lvl2_Mg_3 <- cGENIE.data(var = "ocn_Mg", experiment = exp3, depth.level = 2)
lvl2_PO4_3 <- cGENIE.data(var = "ocn_PO4", experiment = exp3, depth.level = 2)
lvl2_SO4_3 <- cGENIE.data(var = "ocn_SO4", experiment = exp3, depth.level = 2)
lvl2_L_3 <- cGENIE.data(var = "ocn_L", experiment = exp3, depth.level = 2)
lvl2_FeL_3 <- cGENIE.data(var = "ocn_FeL", experiment = exp3, depth.level = 2)
lvl2_DOM_3 <- cGENIE.data(var = "ocn_DOM_C", experiment = exp3, depth.level = 2)
lvl2_POC_3 <- cGENIE.data(var = "bio_fparttot_POC", experiment = exp3, depth.level = 2)

# Define datasets with all variables (pre and post)
            colintest <- list(
              pH = lvl2_pH_1, O2 = lvl2_O2_1, temp = lvl2_temp_1, H2S = lvl2_H2S_1,
              SO4 = lvl2_SO4_1,sal = lvl2_sal_1, ca = lvl2_Ca_1, POC = lvl2_POC_1,
              ALK = lvl2_ALK_1, DIC = lvl2_DIC_1, Fe = lvl2_Fe_1, Mg = lvl2_Mg_1,
              L = lvl2_L_1, FeL = lvl2_FeL_1
              )
            
            colintest_post <- list(
              pH = lvl2_pH_3, O2 = lvl2_O2_3, temp = lvl2_temp_3, H2S = lvl2_H2S_3, 
              POC = lvl2_POC_3, SO4 = lvl2_SO4_3, sal = lvl2_sal_3, ca = lvl2_Ca_3,
              ALK = lvl2_ALK_3, DIC = lvl2_DIC_3, Fe = lvl2_Fe_3, Mg = lvl2_Mg_3, 
              L = lvl2_L_3, FeL = lvl2_FeL_3
              )

# Define datasets with important variables (pre and post)
env_datasets <- list(
  pH = lvl2_pH_1, O2 = lvl2_O2_1, temp = lvl2_temp_1, H2S = lvl2_H2S_1, POC = lvl2_POC_1, SO4 = lvl2_SO4_1
)

env_datasets3 <- list(
  pH = lvl2_pH_3, O2 = lvl2_O2_3, temp = lvl2_temp_3, H2S = lvl2_H2S_3, POC = lvl2_POC_3, SO4 = lvl2_SO4_3
)

# Datasets without collniearity (pre - no o2 and no temp)
env_datasets_sans_o2 <- list(
  pH = lvl2_pH_1,temp = lvl2_temp_1, H2S = lvl2_H2S_1, POC = lvl2_POC_1, SO4 = lvl2_SO4_1)
env_datasets_sans_temp <- list(
  pH = lvl2_pH_1, O2 = lvl2_O2_1, H2S = lvl2_H2S_1, POC = lvl2_POC_1, SO4 = lvl2_SO4_1)

# Post no pH and no o2
env_datasets_sans_pH_post <- list(
  temp = lvl2_temp_3, O2 = lvl2_O2_3, H2S = lvl2_H2S_3, POC = lvl2_POC_3, SO4 = lvl2_SO4_3)
env_datasets_sans_o2_post <- list(
  pH = lvl2_pH_3, temp = lvl2_temp_3, H2S = lvl2_H2S_3, POC = lvl2_POC_3, SO4 = lvl2_SO4_3)

save_cache("03_climate", c(
  ls(pattern = "^lvl2_"),
  "colintest", "colintest_post", "env_datasets", "env_datasets3",
  "env_datasets_sans_o2", "env_datasets_sans_temp", "env_datasets_sans_pH_post", "env_datasets_sans_o2_post"
))

############################################################################################################
# SECTION 04: Extract environment at each occurrence and build the raster stacks
############################################################################################################
# Reads cache : 02_split, 03_climate
# Writes cache: 04_extracted: epme_data_pre/post (with env columns), *_colintest, Env_rasters_* stacks
# NOTE: Loading 02_split first resets epme_data_pre/post to their un-extracted state, so re-running is safe.

load_cache("02_split")
load_cache("03_climate")

###################################
# Extracting variable data (*pre*)
###################################
for (var_name in names(env_datasets)) {
  message(paste("Extracting:", var_name))
  
  extractor <- nearest_ocean_extractor(env_datasets[[var_name]], max_dist = tolerate_dist)
  epme_data_pre[[var_name]] <- sapply(1:nrow(epme_data_pre), function(i) {
    extractor(epme_data_pre$paleolng[i], epme_data_pre$paleolat[i])
  })
}

# Remove NAs and negative O2 from points
epme_data_pre <- epme_data_pre %>%
  filter(!is.na(temp), O2 >= 0)

# Generate rasters
raster_list <- lapply(env_datasets, function(df) {
  cGENIE_df_to_raster(
    df = df,
    value_col = "var",
    template_rast = template_rast
  )
})

# Convert the list to a multi-layer SpatRaster object
Env_rasters_all_pre <- rast(raster_list)
Env_rasters_all_pre <- mask(Env_rasters_all_pre, sum(Env_rasters_all_pre))
Env_rasters_all_pre <- mask_negative_O2(Env_rasters_all_pre, lvl2_O2_1, template_rast)

###################################
# Extracting variable data (*post*)
###################################
for (var_name in names(env_datasets3)) {
  message(paste("Extracting:", var_name))
  
  extractor <- nearest_ocean_extractor(env_datasets3[[var_name]], max_dist = tolerate_dist)
  epme_data_post[[var_name]] <- sapply(1:nrow(epme_data_post), function(i) {
    extractor(epme_data_post$paleolng[i], epme_data_post$paleolat[i])
  })
}

# Remove NAs and negative O2 from points
epme_data_post <- epme_data_post %>%
  filter(!is.na(temp), O2 >= 0)

# Generate rasters
raster_list <- lapply(env_datasets3, function(df) {
  cGENIE_df_to_raster(
    df = df,
    value_col = "var",
    template_rast = template_rast
  )
})

# Convert the list to a multi-layer SpatRaster object
Env_rasters_all_post <- rast(raster_list)
Env_rasters_all_post <- mask(Env_rasters_all_post, sum(Env_rasters_all_post))
Env_rasters_all_post <- mask_negative_O2(Env_rasters_all_post, lvl2_O2_3, template_rast)

#################################################
# Extracting variable data for colin test (*pre*)
#################################################
for (var_name in names(colintest)) {
  message(paste("Extracting:", var_name))
  
  extractor <- nearest_ocean_extractor(colintest[[var_name]], max_dist = tolerate_dist)
  epme_data_pre_colintest[[var_name]] <- sapply(1:nrow(epme_data_pre_colintest), function(i) {
    extractor(epme_data_pre_colintest$paleolng[i], epme_data_pre_colintest$paleolat[i])
  })
}

# Remove NAs and negative O2 from points
epme_data_pre_colintest <- epme_data_pre_colintest %>%
  filter(!is.na(temp), O2 >= 0)

# Generate rasters
raster_list <- lapply(colintest, function(df) {
  cGENIE_df_to_raster(
    df = df,
    value_col = "var",
    template_rast = template_rast
  )
})

# Convert the list to a multi-layer SpatRaster object
Env_rasters_colintest <- rast(raster_list)
Env_rasters_colintest <- mask(Env_rasters_colintest, sum(Env_rasters_colintest))
Env_rasters_colintest <- mask_negative_O2(Env_rasters_colintest, lvl2_O2_1, template_rast)

#################################################
# Extracting variable data for colin test (*post*)
#################################################
for (var_name in names(colintest_post)) {
  message(paste("Extracting:", var_name))
  
  extractor <- nearest_ocean_extractor(colintest_post[[var_name]], max_dist = tolerate_dist)
  epme_data_post_colintest_post[[var_name]] <- sapply(1:nrow(epme_data_post_colintest_post), function(i) {
    extractor(epme_data_post_colintest_post$paleolng[i], epme_data_post_colintest_post$paleolat[i])
  })
}

# Remove NAs and negative O2 from points
epme_data_post_colintest_post <- epme_data_post_colintest_post %>%
  filter(!is.na(temp), O2 >= 0)

# Generate rasters
raster_list <- lapply(colintest_post, function(df) {
  cGENIE_df_to_raster(
    df = df,
    value_col = "var",
    template_rast = template_rast
  )
})

# Convert the list to a multi-layer SpatRaster object
Env_rasters_colintest_post <- rast(raster_list)
Env_rasters_colintest_post <- mask(Env_rasters_colintest_post, sum(Env_rasters_colintest_post))
Env_rasters_colintest_post <- mask_negative_O2(Env_rasters_colintest_post, lvl2_O2_3, template_rast)

save_cache("04_extracted", c(
  "epme_data_pre", "epme_data_post", "epme_data_pre_colintest", "epme_data_post_colintest_post",
  "Env_rasters_all_pre", "Env_rasters_all_post", "Env_rasters_colintest", "Env_rasters_colintest_post"
))
