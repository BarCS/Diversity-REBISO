library(gmodels)

####Taxonomic beta diversity####

betaTAX<-read.csv("Taxonomic beta.csv", header = T)
betaTAX
names(betaTAX)
m<-lm(Beta~Parcelas, data = betaTAX)
summary(m)

EE_ER<- c(1,0,0,0,0,0)
EE_NSJ<- c(1,1,0,0,0,0)
ER_NSJ<- c(1,0,1,0,0,0)
VC_EE<- c(1,0,0,1,0,0)
VC_ER<- c(1,0,0,0,1,0)
VC_NSJ<- c(1,0,0,0,0,1)


estimable(m, rbind(EE_ER,EE_NSJ,ER_NSJ,VC_EE,VC_ER,VC_NSJ))

comparaciones<-estimable(m, rbind(EE_ER-EE_NSJ,EE_ER-ER_NSJ,EE_ER-VC_EE,EE_ER-VC_ER,EE_ER-VC_NSJ,EE_NSJ-ER_NSJ,EE_NSJ-VC_EE,EE_NSJ-VC_ER,EE_NSJ-VC_NSJ,ER_NSJ-VC_EE,ER_NSJ-VC_ER,ER_NSJ-VC_NSJ,VC_EE-VC_ER,VC_EE-VC_NSJ,VC_ER-VC_NSJ))

medias<-estimable(m, rbind(EE_ER,EE_NSJ,ER_NSJ,VC_EE,VC_ER,VC_NSJ))[,1] 

error<-estimable(m, rbind(EE_ER,EE_NSJ,ER_NSJ,VC_EE,VC_ER,VC_NSJ))[,2] 

write.table(comparaciones, file= "BETA TAX COMPARISONS.csv", sep=",", row.names = T)

####Functional beta diversity####

betaFun<-read.csv("Functional beta.csv", header = T)
betaFun
names(betaFun)
m2<-lm(Beta~Parcelas, data = betaFun)
summary(m2)

EE_ER<- c(1,0,0,0,0,0)
EE_NSJ<- c(1,1,0,0,0,0)
ER_NSJ<- c(1,0,1,0,0,0)
VC_EE<- c(1,0,0,1,0,0)
VC_ER<- c(1,0,0,0,1,0)
VC_NSJ<- c(1,0,0,0,0,1)

estimable(m2, rbind(EE_ER,EE_NSJ,ER_NSJ,VC_EE,VC_ER,VC_NSJ))

comparacionesFUN<-estimable(m2, rbind(EE_ER-EE_NSJ,EE_ER-ER_NSJ,EE_ER-VC_EE,EE_ER-VC_ER,EE_ER-VC_NSJ,EE_NSJ-ER_NSJ,EE_NSJ-VC_EE,EE_NSJ-VC_ER,EE_NSJ-VC_NSJ,ER_NSJ-VC_EE,ER_NSJ-VC_ER,ER_NSJ-VC_NSJ,VC_EE-VC_ER,VC_EE-VC_NSJ,VC_ER-VC_NSJ))

medias2<-estimable(m2, rbind(EE_ER,EE_NSJ,ER_NSJ,VC_EE,VC_ER,VC_NSJ))[,1] #usa la primera columna que corresponde al estimado
error2<-estimable(m2, rbind(EE_ER,EE_NSJ,ER_NSJ,VC_EE,VC_ER,VC_NSJ))[,2] #usa la segunda columna que corresponde al error

write.table(comparacionesFUN, file= "BETA FUN COMPA.csv", sep=",", row.names = T)