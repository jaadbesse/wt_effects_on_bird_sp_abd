##################################################################################################################
#### Analyses for one model (excluding GAMM) ####
# This script returns, for one model (one species in one rotor state): 
# - The model results in RDS format
# - The summary of model results 
# - If the distance effect is significant according to the summary of model results, the prediction of the 
# relationship between distance to the closest turbine and specific relative abundance, in a plot
# - Results of the VIF
# - Results of the heteroscedasticity test
# - Results of the zero-inflation test
# - Results of the spatial autocorrelation test
#
##################################################################################################################
#### IMPORTANT DISCLAIMERS ####
# The model studied here is an example. This procedure was repeated for 204 unique models.
# To study a different model, please ensure that the following are adapted accordingly :
# - Species name
# - Selected covariates (see SI9 for the covariates of each species)
# - Distribution (NB, Poisson...) and zi formula if needed (always zi~1) (see SI10 for the distributions of 
# each model)
# - Names of result files
#
# For Heteroscedasticity / Zero-inflation / Spatial autocorrelation tests should be concluded upon through 
# graphical interpretation, rather than referring to p-values.
# 
##################################################################################################################
#### Arguments to set ####
# cleaned_data : the final dataset for turbine presence in RDS format
# 
##################################################################################################################

####Packages####
library(glmmTMB)
library(dplyr)
library(ggplot2)
library(cowplot)
library(gridExtra)
library(performance)
library(tibble)
library(stringr)
library(glmmTMB)
library(DHARMa)

####Setup####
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
cleaned_data_slow_100 <- cleaned_data[cleaned_data$wind_speed_100<3,] #For inferred rotor operation times models
cleaned_data_high_100 <- cleaned_data[cleaned_data$wind_speed_100>=3,] #For inferred rotor stoppage times models

data <- cleaned_data #OR cleaned_data_high_100 for inferred rotor operation times models OR cleaned_data_slow_100 for inferred rotor stoppage times models


####I - Model computation and summary####
model <- glmmTMB(
  Streptopelia.decaocto ~ #DO NOT FORGET TO CHANGE NAMES ACCORDINGLY IF NEEDED
    distance_wt_scaled + I(distance_wt_scaled^2) + 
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
  #ziformula = ~ 1, #IF AND ONLY IF ZANB, ZAP OR ZIP distribution for this model (see SI11)
  data = data, 
  family = nbinom2, #OR poisson OR truncated_nbinom2 OR truncated_poisson depending on the distribution for this model (see SI11)
  na.action = na.fail
)
saveRDS(model, "Streptopelia_decaocto_turbine_presence_model.rds") #Change name accordingly
sink("Summary_Streptopelia_decaocto_turbine_presence.txt") #Change name accordingly
summary(model)
sink()

####II - Distance effect prediction####

#Done if and only if either component of the distance effect (or both) is significant

#Acquire distance effect coefficients
model_summary <- summary(model)
coefficients <- model_summary$coefficients
coeff_matrix <- coefficients[["cond"]]
linear_effect <- coeff_matrix["distance_wt_scaled", ]
quadratic_effect <- coeff_matrix["I(distance_wt_scaled^2)", ]
p_linear <- ifelse(linear_effect["Pr(>|z|)"] < 0.001, "<0.001", round(linear_effect["Pr(>|z|)"], 3))
p_quadratic <- ifelse(quadratic_effect["Pr(>|z|)"] < 0.001, "<0.001", round(quadratic_effect["Pr(>|z|)"], 3))

#Either predict because the distance effect is significant or skip to VIF
if (p_linear < 0.05 | p_quadratic < 0.05 | p_linear == "<0.001" | p_quadratic == "<0.001") {  # Calculate abundance difference between 0m and 5000m

#Define the sequence of unscaled distance values (100m intervals up to 10000m)
distance_wt_unscaled_seq <- seq(0, 10000, by = 10)

#Convert unscaled distances to scaled distances
mean_distance_wt_unscaled <- mean(data$distance_wt, na.rm = TRUE) 
sd_distance_wt_unscaled <- sd(data$distance_wt, na.rm = TRUE) 

#Create the grid data frame
grid_data <- data.frame(distance_wt = distance_wt_unscaled_seq)

#Compute scaled values
grid_data$distance_wt_scaled <- (grid_data$distance_wt - mean_distance_wt_unscaled) / sd_distance_wt_unscaled

#Remove the anomalous values
grid_data <- grid_data[grid_data$distance_wt>=0,]
grid_data <- grid_data[grid_data$distance_wt<=10000,]

#Add all predictors to grid_data, including non-significant ones, using their mean values
grid_data$wind_speed_10_scaled <- mean(data$wind_speed_10_scaled, na.rm = TRUE)
grid_data$wind_speed_100_scaled <- mean(data$wind_speed_100_scaled, na.rm = TRUE)
grid_data$altitude_scaled <- mean(data$altitude_scaled, na.rm = TRUE)
grid_data$delta_altitude_scaled <- mean(data$delta_altitude_scaled, na.rm = TRUE)
grid_data$delta_temperature_scaled <- mean(data$delta_temperature_scaled, na.rm = TRUE)
grid_data$delta_precipitations_scaled <- mean(data$delta_precipitations_scaled, na.rm = TRUE)
grid_data$BIO1_scaled <- mean(data$BIO1_scaled, na.rm = TRUE)
grid_data$BIO12_scaled <- mean(data$BIO12_scaled, na.rm = TRUE)
grid_data$julian_day_scaled <- mean(data$julian_day_scaled, na.rm = TRUE)
grid_data$shannon_index_100m_scaled <- mean(data$shannon_index_100m_scaled, na.rm = TRUE)
grid_data$shannon_index_250m_scaled <- mean(data$shannon_index_250m_scaled, na.rm = TRUE)
grid_data$shannon_index_500m_scaled <- mean(data$shannon_index_500m_scaled, na.rm = TRUE)
grid_data$shannon_index_1000m_scaled <- mean(data$shannon_index_1000m_scaled, na.rm = TRUE)
grid_data$time_since_scaled <- mean(data$time_since_scaled, na.rm = TRUE)
grid_data$agricultural_area_100m_scaled <- mean(data$agricultural_area_100m_scaled, na.rm = TRUE)
grid_data$agricultural_area_250m_scaled <- mean(data$agricultural_area_250m_scaled, na.rm = TRUE)
grid_data$agricultural_area_500m_scaled <- mean(data$agricultural_area_500m_scaled, na.rm = TRUE)
grid_data$agricultural_area_1000m_scaled <- mean(data$agricultural_area_1000m_scaled, na.rm = TRUE)
grid_data$urban_area_100m_scaled <- mean(data$urban_area_100m_scaled, na.rm = TRUE)
grid_data$urban_area_250m_scaled <- mean(data$urban_area_250m_scaled, na.rm = TRUE)
grid_data$urban_area_500m_scaled <- mean(data$urban_area_500m_scaled, na.rm = TRUE)
grid_data$urban_area_1000m_scaled <- mean(data$urban_area_1000m_scaled, na.rm = TRUE)
grid_data$Light_pollution_100m_scaled <- mean(data$Light_pollution_100m_scaled, na.rm = TRUE)
grid_data$Light_pollution_250m_scaled <- mean(data$Light_pollution_250m_scaled, na.rm = TRUE)
grid_data$Light_pollution_500m_scaled <- mean(data$Light_pollution_500m_scaled, na.rm = TRUE)
grid_data$Light_pollution_1000m_scaled <- mean(data$Light_pollution_1000m_scaled, na.rm = TRUE)
grid_data$SWF_proportion_100m_scaled <- mean(data$SWF_proportion_100m_scaled, na.rm = TRUE)
grid_data$SWF_proportion_250m_scaled <- mean(data$SWF_proportion_250m_scaled, na.rm = TRUE)
grid_data$SWF_proportion_500m_scaled <- mean(data$SWF_proportion_500m_scaled, na.rm = TRUE)
grid_data$SWF_proportion_1000m_scaled <- mean(data$SWF_proportion_1000m_scaled, na.rm = TRUE)
grid_data$forest_100m_scaled <- mean(data$forest_100m_scaled, na.rm = TRUE)
grid_data$forest_250m_scaled <- mean(data$forest_250m_scaled, na.rm = TRUE)
grid_data$forest_500m_scaled <- mean(data$forest_500m_scaled, na.rm = TRUE)
grid_data$forest_1000m_scaled <- mean(data$forest_1000m_scaled, na.rm = TRUE)
grid_data$water_100m_scaled <- mean(data$water_100m_scaled, na.rm = TRUE)
grid_data$water_250m_scaled <- mean(data$water_250m_scaled, na.rm = TRUE)
grid_data$water_500m_scaled <- mean(data$water_500m_scaled, na.rm = TRUE)
grid_data$water_1000m_scaled <- mean(data$water_1000m_scaled, na.rm = TRUE)
grid_data$water_distance_scaled <- mean(data$water_distance_scaled, na.rm = TRUE)
grid_data$wake_effect_10_scaled <- mean(data$wake_effect_10_scaled, na.rm = TRUE)
grid_data$wake_effect_100_scaled <- mean(data$wake_effect_100_scaled, na.rm = TRUE)
grid_data$BIO4_scaled <- mean(data$BIO4_scaled, na.rm = TRUE)
grid_data$BIO15_scaled <- mean(data$BIO15_scaled, na.rm = TRUE)

#Make one set of data for each program to account for the program effect
grid_data$program <- "STOC"
grid_data2 <- grid_data
grid_data3 <- grid_data2
grid_data3$program <- "EPOC-ODF"
grid_data2 <- rbind(grid_data2,grid_data3)
grid_data3$program <- "EPOC"
grid_data2 <- rbind(grid_data2,grid_data3)

#Make predictions for the grid
predictions_grid <- predict(model, newdata = grid_data2, type = "response", se=TRUE, re.form = ~0)
grid_data2$predicted_abundance <- predictions_grid$fit
grid_data2$se <- predictions_grid$se.fit
grid_data_mean <- grid_data2 %>%
  group_by(distance_wt, distance_wt_scaled) %>%
  summarise(
    predicted_abundance = mean(predicted_abundance),
    se = sqrt(mean(se^2)),
    .groups = "drop"
  )
grid_data <- grid_data_mean

#95% confidence interval
grid_data$CI_lower <- grid_data$predicted_abundance - (1.96 * grid_data$se)
grid_data$CI_upper <- grid_data$predicted_abundance + (1.96 * grid_data$se)

#75% Confidence Interval
grid_data$CI_lower_75 <- grid_data$predicted_abundance - (1.15 * grid_data$se)
grid_data$CI_upper_75 <- grid_data$predicted_abundance + (1.15 * grid_data$se)

#68.27% Confidence Interval (équivalent de valeur SE)
grid_data$CI_lower_68 <- grid_data$predicted_abundance - grid_data$se
grid_data$CI_upper_68 <- grid_data$predicted_abundance + grid_data$se

#50% Confidence Interval
grid_data$CI_lower_50 <- grid_data$predicted_abundance - (0.675 * grid_data$se)
grid_data$CI_upper_50 <- grid_data$predicted_abundance + (0.675 * grid_data$se)

#Calculate scaled values for the desired unscaled breakpoints
unscaled_breaks <- c(0, 2500, 5000, 7500, 10000)  
mean_distance_wt_unscaled <- mean(data$distance_wt, na.rm = TRUE)
sd_distance_wt_unscaled <- sd(data$distance_wt, na.rm = TRUE)
scaled_breaks <- (unscaled_breaks - mean_distance_wt_unscaled) / sd_distance_wt_unscaled

#Convert the unscaled breakpoints to rounded labels
break_labels <- format(round(unscaled_breaks), nsmall = 0, trim = TRUE)

#Name the species column in the same way as prediction results
data$predicted_abundance <- data$Streptopelia.decaocto #Change species abundance column name accordingly if a different species is studied

# Update the main plot with new legend labels
main_plot <- ggplot(grid_data, aes(x = distance_wt_scaled, y = predicted_abundance)) +
  geom_point() +
  geom_ribbon(aes(ymin = CI_lower, ymax = CI_upper), alpha = 0.2, fill = "red", color = "red", linetype = "solid") + 
  geom_ribbon(aes(ymin = CI_lower_75, ymax = CI_upper_75), alpha = 0.2, fill = "orange", color = "orange", linetype = "solid") +
  geom_ribbon(aes(ymin = CI_lower_68, ymax = CI_upper_68), alpha = 0.2, fill = "green", color = "green", linetype = "solid") +
  geom_ribbon(aes(ymin = CI_lower_50, ymax = CI_upper_50), alpha = 0.2, fill = "blue", color = "blue", linetype = "solid") + 
  scale_x_continuous(breaks = scaled_breaks,  # Use the calculated scaled values
                     labels = unscaled_breaks) +  # Use the corresponding unscaled values as labels
  labs(x = "Distance to closest turbine",
       y = "Predicted relative abundance\n(Streptopelia decaocto)") + #Change species name accordingly if a different species is studied
  theme_minimal() +
  theme(legend.position = "right",plot.title = element_text(hjust = 0.5)) 

main_plot

ggsave("Plot_Streptopelia_decaocto_turbine_presence.png", width = 19.2, height = 10.8, dpi = 300) #Change species name accordingly if a different species is studied

} else {print("No significant distance effect")}


####III - VIF####

model_name <- "Streptopelia_decaocto_turbine_presence_model"

# Fonction pour traiter un modèle
vif_model <- function(model) {
  
  # Calcul des VIF
  vif <- tryCatch({
    check_collinearity(model, component = "all") %>%
      as.data.frame()
  }, error = function(e) {
    message("VIF cannot be calculated for : ", model_name)
    return(data.frame(Term = NA, VIF = NA))
  })
  
  # Détection automatique des variables utilisées
  wake_effect <-
    if ("wake_effect_100_scaled" %in% vif$Term) {
      "wake_effect_100_scaled"
    } else if ("wake_effect_10_scaled" %in% vif$Term) {
      "wake_effect_10_scaled"
    } else {
      NA
    }
  
  wind <-
    if ("wind_speed_100_scaled" %in% vif$Term) {
      "wind_speed_100_scaled"
    } else if ("wind_speed_10_scaled" %in% vif$Term) {
      "wind_speed_10_scaled"
    } else {
      NA
    }
  
  interaction <-
    if (!is.na(wake_effect))
      paste0("distance_wt_scaled:", wake_effect)
  else
    NA
  
  # Fonction pour extraire un VIF
  get_vif <- function(var) {
    val <- vif[vif$Term == var, "VIF"]
    if (length(val) == 0) NA else val
  }
  
  tibble(
    vif_distance = get_vif("distance_wt_scaled"),
    vif_distance2 = get_vif("I(distance_wt_scaled^2)"),
    vif_sillage = get_vif(wake_effect),
    vif_interaction = get_vif(interaction),
    vif_temp = get_vif("delta_temperature_scaled"),
    vif_precip = get_vif("delta_precipitations_scaled"),
    vif_wind = get_vif(wind),
    vif_total_mean = ifelse(all(is.na(vif$VIF)),
                                NA,
                                mean(vif$VIF, na.rm = TRUE))
  )
}

VIF <- vif_model(model)

####IV - Heteroscedasticity / Zero-inflation / Spatial autocorrelation####

#Residuals
simulationOutput <- simulateResiduals(fittedModel = model, plot = TRUE)

#Zero-inflation
testZeroInflation(simulationOutput)

#Spatial autocorrelation
#Convert coordinates in numeric format
data$longitude <- as.numeric(
  gsub(",", ".", data$longitude, fixed = TRUE)
)
data$latitude <- as.numeric(
  gsub(",", ".", data$latitude, fixed = TRUE)
)

#Removal of duplicate locations
data$longitude <- as.numeric(data$longitude)
data$latitude <- as.numeric(data$latitude)
data_no_repeat <- data[!duplicated(paste(data$longitude, data$latitude)), ]
# Randomly sample a subset of unique locations
if(nrow(data_no_repeat) > 10000){
data_sample <- data_no_repeat[sample(1:nrow(data_no_repeat), size = 10000), ]  #Adjust size
print("Sampled for spatial autocorrelation test")
} else {
data_sample <- data_no_repeat
print("No sampling necessary for spatial autocorrelation test")
}
#Refitter le modèle
model_sample <- glmmTMB(
  Streptopelia.decaocto ~ #DO NOT FORGET TO CHANGE NAMES ACCORDINGLY IF NEEDED
    distance_wt_scaled + I(distance_wt_scaled^2) + 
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
  #ziformula = ~ 1, #IF AND ONLY IF ZANB, ZAP OR ZIP distribution for this model (see SI11)
  data = data_sample, 
  family = nbinom2, #OR poisson OR truncated_nbinom2 OR truncated_poisson depending on the distribution for this model (see SI11)
  na.action = na.fail
)
#Produire simulation output
simulationOutput_sample <- simulateResiduals (fittedModel = model_sample, plot = T) 
#Calculus in question
testSpatialAutocorrelation(simulationOutput = simulationOutput_sample, x = data_sample$longitude, y = data_sample$latitude)
