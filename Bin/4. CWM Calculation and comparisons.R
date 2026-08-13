library(FD)
library(picante)
library(tidyr)
library(dplyr)

####Calculation of CWM####
rasgos<-read.csv("RasgosDummies.csv", row.names=1, header = T)
rasgos
abu<-read.csv("CWM_abundancia.csv", row.names =1, header = T)
abu

resultados<-dbFD(rasgos, abu)
resultados$CWM

write.table(resultados$CWM, file= "CWM.csv", sep=",", row.names = T)

####CWM comparisons####

#CWM-Seed dispersal syndrome 
dispersion<-read.csv("CWM dispersion.csv", header = T)
dispersion

m1<-glm(Proportion~Elevation+CWM, family= binomial, data = dispersion)

summary(m1)
anova(m1, test= "Chi")

#CWM-Successional stage
sucesion<-read.csv("CWM sucesion.csv", header = T)
sucesion

m2<-glm(Proportion~Elevation+CWM, family= binomial, data = sucesion)

summary(m2)
anova(m2, test= "Chi")

#Data base for continuous traits
continuos<-read.csv("CWM fuel y basal.csv", header = T)
continuos

#CWM-Basal area
m3<-lm(Area.basal~Elevation, data =continuos)
summary(m3)
anova(m3, test="Chi")

EE<- c(1,0,0,0)
ER<- c(1,1,0,0)
NSJ<- c(1,0,1,0)
VC<- c(1,0,0,1)
library(gmodels)
estimable(m3, rbind(EE, ER, NSJ,VC))
comparaBA<-estimable(m3, rbind(EE-ER, EE-NSJ,EE-VC,ER-NSJ,ER-VC,NSJ-VC))

write.table(comparaBA, file= "comparaBASAL.csv", sep=",", row.names = T)

mediasBA<-estimable(m3, rbind(EE, ER, NSJ,VC))[,1] #usa la primera columna que corresponde al estimado
errorBA<-estimable(m3, rbind(EE, ER, NSJ,VC))[,2] #usa la segunda columna que corresponde al error

#CWM-Fuel preference
m4<-lm(Preferencia~Elevation, data =continuos)
summary(m4)
anova(m4, test="Chi")
EE<- c(1,0,0,0)
ER<- c(1,1,0,0)
NSJ<- c(1,0,1,0)
VC<- c(1,0,0,1)
estimable(m4, rbind(EE, ER, NSJ,VC))
comparaFUEL<-estimable(m4, rbind(EE-ER, EE-NSJ,EE-VC,ER-NSJ,ER-VC,NSJ-VC))

write.table(comparaFUEL, file= "comparaFUEL.csv", sep=",", row.names = T)
