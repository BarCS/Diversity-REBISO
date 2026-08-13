######################### ECOLOGY RESEARCH ################################
#################### REBISO TREES COMMUNITIES #############################
###########################################################################

#Load libreries

library(iNEXT.3D)
library(ape)

# Load data

table <- read.csv("../Data/Abundances.csv", check.names = F, row.names = 1)
functions <- read.csv("../Data/TraitsDummies.csv", check.names = F, row.names = 1)
table_functions <- tabla[match(rownames(functions), rownames(table)),]

match(rownames(table), rownames(functions))


head(table)

# inext3D
output_TD_abun <- iNEXT3D(table, diversity = 'TD', q = c(0,1,2), 
                           datatype = "abundance", conf=0.95, 
                           nboot = 1000)
output_TD_abun
cover = output_TD_abun$TDiNextEst$coverage_based
cover
write_csv(cover, "../Results/coverTD.csv")
ggiNEXT3D(output_TD_abun, type = 1, facet.var = "Assemblage")
ggiNEXT3D(output_TD_abun, type = 1, facet.var = "Order.q")
ggiNEXT3D(output_TD_abun, type = 2, color.var = "Assemblage")
 
 
output_FD_abun <- iNEXT3D(table_functions, diversity = 'FD', q = c(0, 1, 2), 
                           datatype = "abundance", conf=0.95,
                           nboot = 1000, FDdistM = dist, FDtype = "AUC")
output_FD_abun 
coverf = output_FD_abun$FDiNextEst$coverage_based
coverf
write_csv(coverf, "../Results/coverFD_Dummies.csv")
ggiNEXT3D(output_FD_abun, type = 1, facet.var = "Assemblage")
ggiNEXT3D(output_FD_abun, type = 1, facet.var = "Order.q")
ggiNEXT3D(output_FD_abun, type = 2, color.var = "Assemblage")
 

 
 
