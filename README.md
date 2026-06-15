# R_Code
#=================================================================================================================
#installing the packages that will be used for analysis 
#=====================================================================================================
getwd() 
setwd("C:/Users/HP/Desktop/Joac MSc/Joac MSc code") 
install.packages(c("sf", "sp", "raster", "rgdal", "spatialEco", "gstat", "geoR", 
                   "automap", "spdep", "leaflet", "tmap", "maptools", "rgeos",
                   "sfnetworks", "sp","sf","raster","ggplot2","spatialreg" ,
                   "survey","dplyr","plyr", "SDMTools", "stats", "cluster",
                   "dbscan",  "dendextend", "fpc", "rnaturalearth", 
                   "arsenal", "gtsummary", "pwr","lme4", "metafor")) 
install.packages("spgwr") 
install.packages("writexl") 
install.packages("car") 
install.packages("copula") 
install.packages("stats4") 
install.packages("MASS") 
install.packages("GJRM") 
install.packages("lmtest") 
install.packages("officer") 
install.packages("flextable")
update.packages(ask = FALSE) 
#===================================================================================================================
#remove.packages("flextable")    # Remove the package first install.packages("flextable")   # Reinstall the package 
#===================================================================================================================
install.packages("systemfonts") 
devtools::install_version("systemfonts", version = "1.0.4") install.packages("aod")  
install.packages("INLA", 	repos 	= 	"https://inla.r-inladownload.org/R/stable") 
#==================================================================================================================
##Loading the installed packages in readiness of the analysis 
#============================================================================================================
library(INLA) 
library(stats4) 
library(aod) 
library(writexl) 
library(officer) 
library(GJRM) 
library(MASS) 
library(copula)
library(car) 
library(tmap)
library(tidyverse)
library(stats) 
library(cluster) 
library(survey) 
library(spdep) 
library(spatialEco) 
library(dplyr) 
library(spatialreg) 
library(sp) 
library(sf) 
library(raster) 
library(lmtest) 
library(ggplot2) 
library(dplyr) 
library(foreign) 
library(plyr) 
library(psych) 
library(geoR) 
library(spatial) 
library(metafor) 
library(lme4) 
library(gtsummary) 
library(mgcv)
library(broom)
set.seed(123) 
#==============================================================================================================
#Importing data for 2016 MDHS
#==================================================================================================================
data <- read.dta("MWKR7AFL.dta", convert.factors=FALSE)
mydata <- c("caseid","v001", "v002", "v012","v024", "v025", "v106","v120",  "v130", "v131","v151", "v152", "v190", "v716", "h1", 
                                                                    "h3","h7", "b19", "m14", "bord", "sdist")
mydata_subset <- subset(data, select = mydata)
#====================================================================================================================
#Defining the age group of the dataset that will be used for analysis
#==============================================================================================================
df <- mydata_subset[mydata_subset$b19 >= 12 & mydata_subset$b19 <= 35, ] 
##Renaming the variables  
names(df)[names(df)=="v012"]<-"Maternal_Age" 
names(df)[names(df)=="v024"]<-"Region" 
names(df)[names(df)=="v025"]<-"Type_of_Residence"
names(df)[names(df)=="v106"]<-"Education_Level"
names(df)[names(df)=="v130"]<-"Religion" 
names(df)[names(df)=="v131"]<-"Ethnicity" 
names(df)[names(df)=="v190"]<-"Wealth_Index" 
names(df)[names(df)=="h1"]<-"Has_health_card" 
names(df)[names(df)=="h3"]<-"Received_DPT1" 
names(df)[names(df)=="h7"]<-"Received_DPT3" 
names(df)[names(df)=="b19"]<-"Age_of_child_in_months" 
names(df)[names(df)=="sdist"]<-"DIST_CODE" 
names(df)[names(df)=="v120"]<-"Exposure_to_Media" 
names(df)[names(df)=="bord"]<-"Birth_Order_Number" 
names(df)[names(df)=="m14"]<-"Number_of_ANC_visits" 
#====================================================================================================
##Creating a variable Zero dose to have value 1 if variable received DTP1 is 0 or 8 which is no received DTP1 or i dont know 
#======================================================================================================
df$Zero_Dose <- ifelse(df$Received_DPT1 %in% c(0,8), 1,
                       ifelse(df$Received_DPT1 %in% c(1,2,3), 0, NA)) 
##Creating a variable DTP3_uptake to have value 1 if variable received DTP1 is 0 or 8 which is no received DTP1 or i dont know 

df$DPT3_uptake <- ifelse(df$Received_DPT3 %in% c(0,8), 1,
                         ifelse(df$Received_DPT3 %in% c(1,2,3), 0, NA)) 
#Creating a variable under immunised if the child received first dose of DPT and did not receive DPT3 
df <- df %>% 
  mutate(Under_Immunized = ifelse(DPT3_uptake == 1, 1, 0)) 
df <- df %>% 
  mutate(Under_Immunized1 = ifelse((Zero_Dose == 0 & DPT3_uptake == 
                                      1), 1, 0)) 
df <- df %>% 
  mutate(Number_ANC_Visit_Cat = case_when( 
    Number_of_ANC_visits >= 1 & Number_of_ANC_visits <= 4 ~ "Inadequate visit", 
    Number_of_ANC_visits >= 5 ~ "Adequate visit",   
  )) 
df <- df %>% 
  mutate(Birth_Order_Number_Cat = case_when( 
    Birth_Order_Number ==1 ~ "1", 
    Birth_Order_Number >= 2 & Birth_Order_Number <= 4 ~ "2-4",   
    Birth_Order_Number >= 5 & Birth_Order_Number <= 7 ~ "5-7", 
    Birth_Order_Number >= 8 ~ ">= 8", 
  ))
df <- df %>% 
  mutate(Maternal_Cat = case_when( 
    Maternal_Age >=15& Maternal_Age <= 24 ~ "15-24", 
    Maternal_Age >= 25 & Maternal_Age <= 34 ~ "25-34",    
    Maternal_Age >= 35 & Maternal_Age <= 44 ~ "35-44", 
    Maternal_Age >= 45 ~ ">= 45", 
  )) 
#cleaning the dataset by removing NAs View(df) 
df$Under_Immunized[is.na(df$Under_Immunized)] 	<- mean(df$Under_Immunized, na.rm = TRUE)

# Mean 
df$Zero_Dose[is.na(df$Zero_Dose)] <- median(df$Zero_Dose, na.rm = TRUE)  # Median 
sum(df$Under_Immunized1) 
sum(df$Under_Immunized) 
sum(df$Zero_Dose)
clean_data<-df
clean_data<-na.omit(clean_data) 
sum(clean_data$Under_Immunized) 
sum(clean_data$Zero_Dose) 

write.csv(clean_data, file = "mydata.csv", row.names = TRUE)
library(GJRM) 
#importing spatial data for Malawian district 
districts = st_read(dsn = "Districts.shp", stringsAsFactors = FALSE) #Merging spatial data with the ditrict proportions for zero dose and under immunised  
districts_sp <- as(districts, "Spatial") 
districts_sp 
pol<-polys.setup(districts_sp) 
##merged_data2 <- merge(districts, clean_data, by.x = c("DIST_CODE"), by.y = c("DIST_CODE"), all.x=TRUE) 
dist<-pol$polys 
dist 
name <- cbind(names(dist), pol$names1)
name 
xt <- list(polys = dist) 
xt 
str(pol) 
dis <- NULL 
for(i in 1:dim(clean_data)[1]){ 
  if(clean_data$DIST_CODE[i]=="101") dis[i] <- 1   
  if(clean_data$DIST_CODE[i]=="102") dis[i] <- 2  
  if(clean_data$DIST_CODE[i]=="103") dis[i] <- 3  
  if(clean_data$DIST_CODE[i]=="104") dis[i] <- 4   
  if(clean_data$DIST_CODE[i]=="105") dis[i] <- 5   
  if(clean_data$DIST_CODE[i]=="106") dis[i] <- 6   
  if(clean_data$DIST_CODE[i]=="107") dis[i] <- 7   
  if(clean_data$DIST_CODE[i]=="201") dis[i] <- 8   
  if(clean_data$DIST_CODE[i]=="202") dis[i] <- 9   
  if(clean_data$DIST_CODE[i]=="203") dis[i] <- 10  
  if(clean_data$DIST_CODE[i]=="204") dis[i] <- 11   
  if(clean_data$DIST_CODE[i]=="205") dis[i] <- 12   
  if(clean_data$DIST_CODE[i]=="206") dis[i] <- 13   
  if(clean_data$DIST_CODE[i]=="207") dis[i] <- 14   
  if(clean_data$DIST_CODE[i]=="208") dis[i] <- 15   
  if(clean_data$DIST_CODE[i]=="209") dis[i] <- 16   
  if(clean_data$DIST_CODE[i]=="210") dis[i] <- 17   
  if(clean_data$DIST_CODE[i]=="301") dis[i] <- 18   
  if(clean_data$DIST_CODE[i]=="302") dis[i] <- 19   
  if(clean_data$DIST_CODE[i]=="303") dis[i] <- 20   
  if(clean_data$DIST_CODE[i]=="304") dis[i] <- 21   
  if(clean_data$DIST_CODE[i]=="305") dis[i] <- 22   
  if(clean_data$DIST_CODE[i]=="306") dis[i] <- 23   
  if(clean_data$DIST_CODE[i]=="307") dis[i] <- 24   
  if(clean_data$DIST_CODE[i]=="308") dis[i] <- 25   
  if(clean_data$DIST_CODE[i]=="309") dis[i] <- 26   
  if(clean_data$DIST_CODE[i]=="310") dis[i] <- 27   
  if(clean_data$DIST_CODE[i]=="311") dis[i] <- 28   
  if(clean_data$DIST_CODE[i]=="312") dis[i] <- 29   
  if(clean_data$DIST_CODE[i]=="313") dis[i] <- 30   
  if(clean_data$DIST_CODE[i]=="314") dis[i] <- 31   
  if(clean_data$DIST_CODE[i]=="315") dis[i] <- 32 
} 
clean_data$DIST_CODE <- as.factor(dis) 
clean_data$Religion<-factor(clean_data$Religion) 
clean_data$Education_Level<-factor(clean_data$Education_Level) 
clean_data$Type_of_Residence<-factor(clean_data$Type_of_Residence)
clean_data$Region<-factor(clean_data$Region) 
clean_data$Wealth_Index<-factor(clean_data$Wealth_Index)
clean_data$Ethnicity<-factor(clean_data$Ethnicity) 
clean_data$Number_ANC_Visit_Cat<-factor(clean_data$Number_ANC_Visit_Cat) 
clean_data$Exposure_to_Media<-factor(clean_data$Exposure_to_Media) 
clean_data$Birth_Order_Number_Cat<-factor(clean_data$Birth_Order_Number_Cat) 
clean_data$Maternal_Cat<-factor(clean_data$Maternal_Cat) 
uni_zero <- gam(
  Zero_Dose ~ Ethnicity + Religion + Education_Level +
    Wealth_Index + Region + Type_of_Residence +
    Birth_Order_Number_Cat +
    s(Maternal_Age) +
    Number_ANC_Visit_Cat +
    Exposure_to_Media +
    s(DIST_CODE, bs = "mrf", xt = xt, k = 3),
  
  data = clean_data,
  family = binomial(link = "logit"),
  method = "REML"
)

summary(uni_zero)

uni_under <- gam(
  Under_Immunized ~ Ethnicity + Religion +
    Education_Level + Wealth_Index +
    Region + Type_of_Residence +
    Birth_Order_Number_Cat +
    Maternal_Cat +
    Number_ANC_Visit_Cat +
    Exposure_to_Media +
    s(DIST_CODE, bs = "mrf", xt = xt, k = 3),
  
  data = clean_data,
  family = binomial(link = "logit"),
  method = "REML"
)

summary(uni_under)

AIC(uni_zero)
AIC(uni_under)
AIC(model1)


formula_list <- list( 
  Zero_Dose ~ Ethnicity + Religion  + Education_Level + Wealth_Index +Region +Type_of_Residence +s(Maternal_Age) + s(DIST_CODE, bs = "mrf", xt = xt, k=3), 
  Under_Immunized ~ Ethnicity + Religion  + Education_Level + Wealth_Index +Region +Type_of_Residence + s(Maternal_Age) + s(DIST_CODE, bs = "mrf", xt = xt, k=3) 
) 
formula_list1 <- list( 
  Zero_Dose ~ Ethnicity + Religion  + Education_Level + Wealth_Index +Region +Type_of_Residence + Birth_Order_Number_Cat+s(Maternal_Age) + Number_ANC_Visit_Cat + Exposure_to_Media + s(DIST_CODE, bs = "mrf", xt = xt, k=3), 
  Under_Immunized ~ Ethnicity + Religion  + Education_Level + Wealth_Index 	+Region 	+Type_of_Residence 	+  Birth_Order_Number_Cat+Maternal_Cat 	+ 	Number_ANC_Visit_Cat 	+ Exposure_to_Media + s(DIST_CODE, bs = "mrf", xt = xt, k=3)   
) 
model1 <- gjrm(formula = formula_list1,
               data = clean_data,   
               copula = "N",  
               margins = c("logit", "logit"),    
               model = "B")  # B for bivariate model summary(model1) 
summary(model1)
AIC(model1)

model2 <- gjrm(formula = formula_list1,
               data = clean_data,   
               copula = "C0",  
               margins = c("logit", "logit"),    
               model = "B")  # B for bivariate model summary(model1) 
summary(model2)
AIC(model2)

model3 <- gjrm(formula = formula_list1,
               data = clean_data,   
               copula = "F",  
               margins = c("logit", "logit"),    
               model = "B")  # B for bivariate model summary(model1) 
summary(model3)
AIC(model3)

model4 <- gjrm(formula = formula_list1,
               data = clean_data,   
               copula = "G0",  
               margins = c("logit", "logit"),    
               model = "B")  # B for bivariate model summary(model1) 
summary(model4)















