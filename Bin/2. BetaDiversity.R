######################### ECOLOGY RESEARCH ################################
#################### REBISO TREES COMMUNITIES #############################
###########################################################################


################################################################################
########################### Tax Diversity ######################################
################################################################################

### 1. Load packages
require(betapart)
require(vegan)


### 2. Load species data with ausence-presence
data <- read.csv("../Data/beta_data_plots.csv", check.names = F, row.names = 1)


### 3. Calculate beta diversity and its components
beta_multi <- beta.multi(data, index.family = "sorensen")
print(beta_multi)

beta_pair <- beta.pair(data, index.family = "sorensen")
beta_sim <- as.matrix(beta_pair$beta.sim) 
write.csv(beta_sim, "../Results/turnover_plotsTD.csv")

beta_sne <- as.matrix(beta_pair$beta.sne) 
write.csv(beta_sne, "../Results/nestedness_plotsTD.csv")

beta_sor <- as.matrix(beta_pair$beta.sor) 
write.csv(beta_sor, "../Results/dissimilarity_plotsTD.csv")


### 4. Obtain the distances between altitudes 
altitude <- read.csv("../Data/Altitude_plots_aver.csv", check.names = F)
altitude

dist_altitude <- dist(altitude, method = "euclidean")
dist_altitude = as.matrix(dist_altitude)
write.csv(dist_altitude, "../Data/distancesPlots_aver.csv")


### 5. Prueba de Mantel
mantel_turnover <- mantel(beta_sim, dist_altitude, method = "pearson", 
                          permutations = 10000)
mantel_turnover 

mantel_nestedness <- mantel(beta_sne, dist_altitude, method = "pearson", 
                            permutations = 10000)
mantel_nestedness

mantel_beta <- mantel(beta_sor, dist_altitude, method = "pearson", 
                      permutations = 10000)
mantel_beta


### 6. Plot significant relationships 
library(ggplot2)

## Turnover
df_sim <- data.frame(
  x = as.vector(as.dist(dist_altitude)),
  y = as.vector(as.dist(beta_sim))
)

ggplot(df_sim, aes(x, y)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    x = "Altitude Distances",
    y = "Taxonomic Spatial Turnover",
    subtitle = paste(
      "Mantel r =", round(mantel_turnover$statistic, 3),
      "P =", mantel_turnoveer$signif
    )
  ) +
  theme_classic()


## Beta
df_sor <- data.frame(
  x = as.vector(as.dist(dist_altitude)),
  y = as.vector(as.dist(beta_sor))
)

ggplot(df_sor, aes(x, y)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    x = "Altitude Distances",
    y = "Taxonomic Beta Diversity",
    subtitle = paste(
      "Mantel r =", round(mantel_beta$statistic, 3),
      "P =", mantel_beta$signif
    )
  ) +
  theme_classic()

################################################################################
############################ Func Diversity ####################################
################################################################################


### 1. Load species data with presence-ausence 
data <- read.csv("../Data/beta_data_plots_inv.csv", check.names = F, row.names = 1)

traits <- read.csv("../Data/TraitsDummies.csv", check.names = F, row.names = 1)


### 2. Do a PCoA from the traits to reduce dimensions 
require(ade4)

# PCoA de rasgos
traits_pcoa <- dudi.pco(dist(traits), scannf = FALSE, nf = 4)
traits_pcoa

write.csv(traits_pcoa$li, "../Data/TraitsPCOA.csv")


### 3. Calculate beta diversity and its components 
func <- functional.beta.pair(data, traits_pcoa$li, index.family="sorensen")
funcbeta_sim <- as.matrix(func$funct.beta.sim)
write.csv(funcbeta_sim, "../Results/turnover_plotsFD.csv")

funcbeta_sne <- as.matrix(func$funct.beta.sne) 
write.csv(funcbeta_sne, "../Results/nestedness_plotsFD.csv")

funcbeta_sor <- as.matrix(func$funct.beta.sor) 
write.csv(funcbeta_sor, "../Results/dissimilarity_plotsFD.csv")


### 4. Load distances between altitudes
dist_altitude <- read.csv("../Data/distancesPlots_aver.csv", check.names = F, row.names = 1)


### 5. Prueba de Mantel
mantel_turnoverF <- mantel(funcbeta_sim, dist_altitude, method = "pearson", permutations = 10000)
mantel_turnoverF

mantel_nestednessF <- mantel(funcbeta_sne, dist_altitude, method = "pearson", permutations = 10000)
mantel_nestednessF 

mantel_betaF <- mantel(funcbeta_sor, dist_altitude, method = "pearson", permutations = 10000)
mantel_betaF


### 5. Plot significant relationships 
df_sne <- data.frame(
  x = as.vector(as.dist(dist_altitude)),
  y = as.vector(as.dist(funcbeta_sne))
)

plot(
  df_sne$x, df_sne$y,
  pch = 16,
  xlab = "Altitude Distances",
  ylab = "Functional Nestedness Component"
)

abline(lm(y ~ x, data = df_sne), lwd = 2)

legend(
  "topleft",
  legend = paste0(
    "Mantel r = ", round(mantel_anidamientoF$statistic,3),
    "\nP = ", mantel_anidamientoF$signif
  ),
  bty = "n"
)


library(ggplot2)

## Anidamiento
df_sneF <- data.frame(
  x = as.vector(as.dist(dist_altitude)),
  y = as.vector(as.dist(funcbeta_sne))
)

ggplot(df_sneF, aes(x, y)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    x = "Altitude Distances",
    y = "Functional Nestedness",
    subtitle = paste(
      "Mantel r =", round(mantel_nestednessF$statistic, 3),
      "P =", mantel_nestednessF$signif
    )
  ) +
  theme_classic()

## Beta
df_sorF <- data.frame(
  x = as.vector(as.dist(dist_altitude)),
  y = as.vector(as.dist(funcbeta_sor))
)

ggplot(df_sorF, aes(x, y)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    x = "Altitude Distances",
    y = "Functional Beta Diversity",
    subtitle = paste(
      "Mantel r =", round(mantel_betaF$statistic, 3),
      "P =", mantel_betaF$signif
    )
  ) +
  theme_classic()
