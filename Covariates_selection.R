##################################################################################################################
#### Covariates selection ####
# This script indicates the most informative covariates for each category. 
# It returns the table of selected covariates for each category, for each species. (see Supporting Information S9)
#
##################################################################################################################
#### Troubleshooting exceptions ####
# For a given covariate category, if no variable was suitable under the tested model structure, we selected a 
# posteriori the most commonly selected candidate variable of the category.
#
##################################################################################################################
#### Arguments to set ####
# data : the final dataset for turbine presence in RDS format
#
# abundances_to_study : the list of abundance columns to use as response variables
#
##################################################################################################################

####Packages####

library(glmmTMB)
library(dplyr)

####Setup####

#Set the dataset 
data <- readRDS("path/to/file/cleaned_data.rds")

#Set which columns/species to study
abundances_to_study <- c("Columba.palumbus",
                         "Turdus.merula",
                         "Fringilla.coelebs",
                         "Sylvia.atricapilla",
                         "Corvus.corone",
                         "Phylloscopus.collybita",
                         "Parus.major",
                         "Erithacus.rubecula",
                         "Troglodytes.troglodytes",
                         "Sturnus.vulgaris",
                         "Alauda.arvensis",
                         "Cyanistes.caeruleus",
                         "Passer.domesticus",
                         "Turdus.philomelos",
                         "Pica.pica",
                         "Streptopelia.decaocto",
                         "Luscinia.megarhynchos",
                         "Prunella.modularis",
                         "Hirundo.rustica",
                         "Carduelis.cannabina",
                         "Cuculus.canorus",
                         "Emberiza.calandra",
                         "Certhia.brachydactyla",
                         "Sylvia.communis",
                         "Carduelis.chloris",
                         "Picus.viridis",
                         "Phasianus.colchicus",
                         "Dendrocopos.major",
                         "Carduelis.carduelis",
                         "Garrulus.glandarius",
                         "Buteo.buteo",
                         "Streptopelia.turtur",
                         "Phoenicurus.ochruros",
                         "Hippolais.polyglotta",
                         "Apus.apus",
                         "Emberiza.cirlus",
                         "Corvus.monedula",
                         "Motacilla.alba",
                         "Sitta.europaea",
                         "Anas.platyrhynchos",
                         "Emberiza.citrinella",
                         "Motacilla.flava",
                         "Cettia.cetti",
                         "Turdus.viscivorus",
                         "Oriolus.oriolus",
                         "Falco.tinnunculus",
                         "Lullula.arborea",
                         "Corvus.frugilegus",
                         "Serinus.serinus",
                         "Anthus.trivialis",
                         "Ardea.cinerea",
                         "Columba.livia",
                         "Saxicola.rubicola",
                         "Columba.livia.f..domestica",
                         "Regulus.ignicapilla",
                         "Aegithalos.caudatus",
                         "Gallinula.chloropus",
                         "Cisticola.juncidis",
                         "Upupa.epops",
                         "Psittacula.krameri",
                         "Sylvia.borin",
                         "Larus.argentatus",
                         "Anthus.pratensis",
                         "Chroicocephalus.ridibundus",
                         "Milvus.migrans",
                         "Phalacrocorax.carbo",
                         "Phylloscopus.trochilus",
                         "Sylvia.melanocephala")

#Setting candidate variables by covariate category
#Wind variables
wind_a <- c("wind_speed_10_scaled","wind_speed_100_scaled")
wind_b <- c("wake_effect_10_scaled","wake_effect_100_scaled")
#Bioclimate
bioclim_a <- c("BIO1_scaled","BIO4_scaled")
bioclim_b <- c("BIO12_scaled","BIO15_scaled")
#Cultures and grasslands
agricultural <- c("agricultural_area_100m_scaled", 
                  "agricultural_area_250m_scaled", 
                  "agricultural_area_500m_scaled", 
                  "agricultural_area_1000m_scaled")
#Urban and transport infrastructures
urban <- c("urban_area_100m_scaled", 
           "urban_area_250m_scaled", 
           "urban_area_500m_scaled", 
           "urban_area_1000m_scaled", 
           "Light_pollution_100m_scaled", 
           "Light_pollution_250m_scaled", 
           "Light_pollution_500m_scaled", 
           "Light_pollution_1000m_scaled")
#Forest
forest <- c("forest_100m_scaled", 
            "forest_250m_scaled", 
            "forest_500m_scaled", 
            "forest_1000m_scaled")
#Small Woody Features
swf <- c("SWF_proportion_100m_scaled", 
         "SWF_proportion_250m_scaled", 
         "SWF_proportion_500m_scaled", 
         "SWF_proportion_1000m_scaled")
#Wetlands
water <- c("water_100m_scaled", 
           "water_250m_scaled", 
           "water_500m_scaled", 
           "water_1000m_scaled", 
           "distance_eau_scaled")
#Landscape heterogeneity
shannon <- c("shannon_index_100m_scaled", 
             "shannon_index_250m_scaled", 
             "shannon_index_500m_scaled", 
             "shannon_index_1000m_scaled")

#Combine all categories into a list for iteration
categories <- list(agricultural = agricultural, 
                   urban = urban, 
                   forest = forest, 
                   swf = swf, 
                   water = water, 
                   shannon = shannon)

#Prepare vector for random effects
columns_random <- c("NUMNAT", "point_code", "Year")

#Set results table
results <- data.frame(
  abundance_column = character(),
  agricultural = character(), 
  urban = character(),
  forest = character(), 
  swf = character(),
  water = character(),
  shannon = character(),
  wind_a = character(),
  wind_b = character(),
  bioclim_a = character(),
  bioclim_b = character(),
  stringsAsFactors = FALSE
)

####Selection loop####
for (abundance_col in abundances_to_study) {
  
  cat("Processing:", abundance_col, "\n")
  
  if (!(abundance_col %in% colnames(data))) {
    warning(paste("No column :", abundance_col))
    next
  }
  
  #Make an empty line to add to results
  best_picks <- data.frame(
    abundance_column = abundance_col,
    agricultural = NA, 
    urban = NA,
    forest = NA, 
    swf = NA,
    water = NA,
    shannon = NA,
    wind_a = NA,
    wind_b = NA,
    bioclim_a = NA,
    bioclim_b = NA,
    stringsAsFactors = FALSE
  )
  
  for (category_name in names(categories)) {
    
    vars <- categories[[category_name]]
    vars <- vars[vars %in% colnames(data)]
    
    if (length(vars) == 0) next
    
    data_sub <- data[, c(abundance_col, vars, columns_random)]
    data_sub <- data_sub[complete.cases(data_sub), ]
    
    if (nrow(data_sub) == 0) next
    
    aics <- c()
    
    for (i in seq_along(vars)) { #Univariate models
      
      v <- vars[i]
      
      cat("Variable :", v, "(", i, "/", length(vars), ")\n")
      
      mod <- glmmTMB(
        as.formula(paste(
          abundance_col, "~", v,
          "+ (1|NUMNAT/point_code) + (1|Year)"
        )),
        data = data_sub,
        family = nbinom2
      )
      
      aics[i] <- AIC(mod)
    }
    
    best_var <- vars[which.min(aics)]
    
    best_picks[[category_name]] <- best_var

  }
  
  wind_aic <- c()
  wind_pairs <- list()
  
  for (i in seq_along(wind_a)) { #Bivariate models for wind covariates
    
    v1 <- wind_a[i]
    v2 <- wind_b[i]
    
    cat("Wind pair :", v1, "+", v2, "(", i, "/", length(wind_a), ")\n")
    
    if (!(v1 %in% colnames(data) &&
          v2 %in% colnames(data))) next
    
    data_sub <- data[, c(abundance_col, v1, v2, columns_random)]
    data_sub <- data_sub[complete.cases(data_sub), ]
    
    if (nrow(data_sub) == 0) next
    
    mod <- glmmTMB(
      as.formula(paste(
        abundance_col, "~", v1, "+", v2,
        "+ (1|NUMNAT/point_code) + (1|Year)"
      )),
      data = data_sub,
      family = nbinom2
    )
    
    wind_aic <- c(wind_aic, AIC(mod))
    wind_pairs[[length(wind_aic)]] <- c(v1, v2)
  }
  
  if (length(wind_aic) > 0) {
    best <- which.min(wind_aic)
    best_picks$wind_a <- wind_pairs[[best]][1]
    best_picks$wind_b <- wind_pairs[[best]][2]
  }

  bioclim_aic <- c()
  bioclim_pairs <- list()
  
  for (i in seq_along(bioclim_a)) { #Bivariate models for bioclimate covariates
    
    v1 <- bioclim_a[i]
    v2 <- bioclim_b[i]
    
    cat("Bioclimate pair :", v1, "+", v2, "(", i, "/", length(bioclim_a), ")\n")
    
    if (!(v1 %in% colnames(data) &&
          v2 %in% colnames(data))) next
    
    data_sub <- data[, c(abundance_col, v1, v2, columns_random)]
    data_sub <- data_sub[complete.cases(data_sub), ]
    
    if (nrow(data_sub) == 0) next
    
    mod <- glmmTMB(
      as.formula(paste(
        abundance_col, "~", v1, "+ I(", v1, "^2) +", v2, "+ I(", v2, "^2) +",
        "(1|NUMNAT/point_code) + (1|Year)"
      )),
      data = data_sub,
      family = nbinom2
    )
    
    bioclim_aic <- c(bioclim_aic, AIC(mod))
    bioclim_pairs[[length(bioclim_aic)]] <- c(v1, v2)
  }
  
  if (length(bioclim_aic) > 0) {
    best <- which.min(bioclim_aic)
    best_picks$bioclim_a <- bioclim_pairs[[best]][1]
    best_picks$bioclim_b <- bioclim_pairs[[best]][2]
  }
  
  #Add the new line to the results table
  results <- bind_rows(results, best_picks)
}

####Save the results table####
write.csv2(results, "Covariates_selection_results.csv", row.names = FALSE)


