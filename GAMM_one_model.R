##################################################################################################################
#### Analyses for one model (excluding GAMM) ####
# This script returns, for one model (one species in one rotor state): 
# - The GAMM results in RDS format
# - The summary of GAMM results 
# - The prediction of the relationship between distance to the closest turbine and specific relative abundance, 
# in a plot
#
##################################################################################################################
#### IMPORTANT DISCLAIMER ####
# The model studied here is an example. This procedure was repeated for the 63 unique models with a significant 
# turbine distance effect.
# To study a different model, please ensure that the following are adapted accordingly :
# - Species name
# - Selected covariates (see SI9 for the covariates of each species)
# - Distribution (NB, Poisson...) (see SI10 for the distributions of each model)
# - Names of result files
# 
# The script shown here was initially used in the GenOuest HPC cluster (genossh.genouest.org). This is an 
# adaptation intended to work from your machine. We must stress that this analysis takes a large amount of time 
# and computing power, thus "committing" your personal machine to the process and nothing else. We advise to 
# favor the use of a cluster instead.
#
# For ZIP, ZAP or ZANB models, the script requires the use of CmdStan, which must be installed on the machine 
# beforehand.
#
##################################################################################################################
#### Arguments to set ####
# cleaned_data : the final dataset for turbine presence in RDS format
# 
# is_zi : if the corrsponding GLMM follows a ZIP, ZAP or ZANB, set as TRUE, otherwise set as FALSE
#
##################################################################################################################

####Packages####
library(mgcv)
library(brms)

####Setup####
is_zi <- FALSE

#Load the dataset 
cleaned_data <- readRDS("path/to/file/cleaned_data.rds")

#Remove rows with NA values
columns_to_check <- c("wind_speed_10_scaled",
                      "wind_speed_100_scaled",
                      "wake_effect_10_scaled",
                      "wake_effect_100_scaled",
                      "julian_day_scaled",
                      "time_since_scaled",
                      "altitude_scaled",
                      "delta_altitude_scaled",
                      "delta_temperature_scaled",
                      "delta_precipitations_scaled",
                      "BIO1_scaled",
                      "BIO4_scaled",
                      "BIO12_scaled",
                      "BIO15_scaled",
                      "agricultural_area_100m_scaled", 
                      "agricultural_area_250m_scaled", 
                      "agricultural_area_500m_scaled", 
                      "agricultural_area_1000m_scaled",
                      "urban_area_100m_scaled", 
                      "urban_area_250m_scaled", 
                      "urban_area_500m_scaled", 
                      "urban_area_1000m_scaled", 
                      "Light_pollution_100m_scaled", 
                      "Light_pollution_250m_scaled", 
                      "Light_pollution_500m_scaled", 
                      "Light_pollution_1000m_scaled",
                      "forest_100m_scaled", 
                      "forest_250m_scaled", 
                      "forest_500m_scaled", 
                      "forest_1000m_scaled",
                      "SWF_proportion_100m_scaled", 
                      "SWF_proportion_250m_scaled", 
                      "SWF_proportion_500m_scaled", 
                      "SWF_proportion_1000m_scaled",
                      "water_100m_scaled", 
                      "water_250m_scaled", 
                      "water_500m_scaled", 
                      "water_1000m_scaled", 
                      "water_distance_scaled",
                      "shannon_index_100m_scaled", 
                      "shannon_index_250m_scaled", 
                      "shannon_index_500m_scaled", 
                      "shannon_index_1000m_scaled",
                      "NUMNAT",
                      "Year",
                      "program")
cleaned_data <- cleaned_data[complete.cases(cleaned_data[, columns_to_check]), ] #For turbine presence models
cleaned_data$NUMNAT <- as.factor(cleaned_data$NUMNAT)
cleaned_data$Year <- as.factor(cleaned_data$Year)
cleaned_data$program <- as.factor(cleaned_data$program)
cleaned_data$point_code <- as.factor(cleaned_data$point_code)
cleaned_data$NUMNAT_point <- interaction(
  cleaned_data$NUMNAT,
  cleaned_data$point_code,
  drop = TRUE
)
cleaned_data_slow_100 <- cleaned_data[cleaned_data$wind_speed_100<3,] #For inferred rotor operation times models
cleaned_data_high_100 <- cleaned_data[cleaned_data$wind_speed_100>=3,] #For inferred rotor stoppage times models

data <- cleaned_data #OR cleaned_data_high_100 for inferred rotor operation times models OR cleaned_data_slow_100 for inferred rotor stoppage times models

if(is_zi == FALSE) {
#Make the model (this WILL take a while : > 8 hrs for cleaned_data_slow_100 to > 1 day for cleaned data)
model_bam <- bam(
  Streptopelia.decaocto ~ #DO NOT FORGET TO CHANGE NAMES ACCORDINGLY IF NEEDED
    s(distance_wt_scaled, bs = "cs") + 
    distance_wt_scaled:wake_effect_10_scaled + wake_effect_10_scaled + #OR wake_effect_100_scaled depending on the species
    wind_speed_10_scaled + #OR wind_speed_100_scaled depending on the species
    altitude_scaled + 
    delta_altitude_scaled + 
    delta_temperature_scaled + 
    delta_precipitations_scaled + 
    BIO4_scaled + I(BIO4_scaled^2) + 
    BIO15_scaled + I(BIO15_scaled^2) + 
    julian_day_scaled + I(julian_day_scaled^2) + 
    time_since_scaled + 
    agricultural_area_100m_scaled + #OR 250m OR 500m OR 1000m depending on the species
    urban_area_100m_scaled + #OR urban_area_250m_scaled OR urban_area_500m_scaled OR urban_area_1000m_scaled OR Light_pollution_100m_scaled OR Light_pollution_250m_scaled OR Light_pollution_500m_scaled OR Light_pollution_100m_scaled
    forest_250m_scaled + #OR 100m OR 500m OR 1000m depending on the species
    SWF_proportion_250m_scaled + #OR 100m OR 500m OR 1000m depending on the species
    water_distance_scaled + #OR water_100m_scaled OR water_250m_scaled OR water_500m_scaled OR water_1000m_scaled depending on the species
    shannon_index_500m_scaled + #OR 100m OR 250m OR 1000m depending on the species
    program +
    s(NUMNAT, bs = "re") + 
    s(NUMNAT_point, bs = "re") + 
    s(Year, bs = "re"),
  data = data,
  family = nb(), #OR poisson()
  discrete = TRUE,  
  nthreads = 8,  #Adjust based on your system
  method = "fREML"
)
#Save the model in case of crash (possible)
saveRDS(model_bam, "GAMM_Streptopelia_decaocto_presence.rds") #Change species name and rotor state accordingly

#Save the summary
sink("GAMM_Streptopelia_decaocto_presence.txt") #Change species name and rotor state accordingly
summary(model_bam)
sink()

#Save the plot
#Define axis breaks based on your scaling
mean_dist <- mean(data$distance_wt, na.rm = TRUE)
sd_dist   <- sd(data$distance_wt, na.rm = TRUE)

#Define unscaled breaks every 500m from 0 to 10000
unscaled_labels <- seq(0, 10000, by = 500)

#Convert them to scaled values
scaled_breaks <- (unscaled_labels - mean_dist) / sd_dist

#Save only the first smooth: s(distance_wt)
jpeg(
  filename = "GAMM_Streptopelia_decaocto_presence.jpg", #Change species name and rotor state accordingly
  width = 3840,
  height = 2160,
  res = 300,
  type = "cairo"
)
#Plot only the first smooth
plot(model_bam, 
     select = 1,               
     rug = TRUE, 
     scheme = 1, 
     xaxt = "n", 
     xlab = "Distance to closest turbine (m)", 
     ylab = "Predicted relative abundance (Streptopelia decaocto)") #Change species name accordingly if a different species is studied
#Custom x-axis
axis(1, at = scaled_breaks, labels = unscaled_labels)
# Confirm save
dev.off()

} else {
  
#Make the model (this will take a while : ~2 hrs)
  model_bam <- brm(
    bf(
      Streptopelia.decaocto ~ #DO NOT FORGET TO CHANGE NAMES ACCORDINGLY IF NEEDED
        s(distance_wt_scaled) +   
        distance_wt_scaled:wake_effect_10_scaled + wake_effect_10_scaled + #OR wake_effect_100_scaled depending on the species
        wind_speed_10_scaled + #OR wind_speed_100_scaled depending on the species
        altitude_scaled + 
        delta_altitude_scaled + 
        delta_temperature_scaled + 
        delta_precipitations_scaled + 
        BIO4_scaled + I(BIO4_scaled^2) + 
        BIO15_scaled + I(BIO15_scaled^2) + 
        julian_day_scaled + I(julian_day_scaled^2) + 
        time_since_scaled + 
        agricultural_area_100m_scaled + #OR 250m OR 500m OR 1000m depending on the species
        urban_area_100m_scaled + #OR urban_area_250m_scaled OR urban_area_500m_scaled OR urban_area_1000m_scaled OR Light_pollution_100m_scaled OR Light_pollution_250m_scaled OR Light_pollution_500m_scaled OR Light_pollution_100m_scaled
        forest_250m_scaled + #OR 100m OR 500m OR 1000m depending on the species
        SWF_proportion_250m_scaled + #OR 100m OR 500m OR 1000m depending on the species
        water_distance_scaled + #OR water_100m_scaled OR water_250m_scaled OR water_500m_scaled OR water_1000m_scaled depending on the species
        shannon_index_500m_scaled + #OR 100m OR 250m OR 1000m depending on the species
        program +
        (1|NUMNAT/point_code) + (1|Year),
      zi ~ 1
    ),
    data = data,
    family = zero_inflated_poisson(),  #OR hurdle_negbinomial() OR hurdle_poisson()
    chains = 4, 
    cores = 4, #Adjust based on your system
    iter = 2000,
    backend = "rstan"  #We use CmdStan for speed
  )
  #Save the model in case of crash (possible)
  saveRDS(model_bam, "GAMM_Streptopelia_decaocto_presence.rds") #Change species name and rotor state accordingly 
  
  #Save the summary
  sink("GAMM_Streptopelia_decaocto_presence.txt")
  summary(model_bam)
  sink()

  #Save the plot
  conditional_effects(model_bam, effects = "distance_wt_scaled")
  plot(conditional_smooths(model_bam))
  
  # Define axis breaks based on your scaling
  mean_dist <- mean(data$distance_wt, na.rm = TRUE)
  sd_dist   <- sd(data$distance_wt, na.rm = TRUE)
  
  # Define unscaled breaks every 500m from 0 to 10000
  unscaled_labels <- seq(0, 10000, by = 500)
  
  # Convert them to scaled values
  scaled_breaks <- (unscaled_labels - mean_dist) / sd_dist
  
  # Obtenir les effets lissés (conditionnels) pour la composante principale (mu)
  smooths <- conditional_smooths(model_bam)
  
  # Voir les noms pour choisir
  names(smooths)  # devrait contenir "s(distance_wt)"
  
  # Save only the first smooth: s(distance_wt)
  jpeg(
    filename = "GAMM_Streptopelia_decaocto_presence.jpg",
    width = 3840,
    height = 2160,
    res = 300,
    type = "cairo"
  )
  ggplot(smooths[[1]], aes(x = distance_wt_scaled, y = estimate__)) +
    geom_line(size = 1.2) +
    geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = 0.2) +
    scale_x_continuous(
      breaks = scaled_breaks,
      labels = unscaled_labels
    ) +
    labs(
      x = "Distance to closest turbine (m)",
      y = "Predicted relative abundance (Streptopelia decaocto)" ##Save the summary
    ) +
    theme_minimal(base_size = 16)
  dev.off()

}

print("DONE !")
