## Western Snowy Plover (Anarhynchus nivosus) nest survival analysis
## Modified code from Barzen et al. (2018; https://github.com/Quantitative-Conservation-Lab/Barzen_etal_2018_TheCondor) and Converse et al. (2013; Eco & Evo 3: 4439-4447)

rm(list = ls())

## Necessary libraries.----
library(tidyverse); library(jagsUI); library(ggplot2); library(lubridate)

## Read in plover observation data.----
#All nests and associated info
firstalive <- read_csv("Data/SNPL_NestInfo_20062018.csv", show_col_types = FALSE) %>%
  mutate(Clutch_initiation_date = mdy(Clutch_initiation_date), Hatch_Date = mdy(Hatch_Date)) %>%
  rename(Date = Clutch_initiation_date)
#Encounter histories by nest
enc.hist <- as.matrix(read_csv("Data/SNPL_Nest_EncounterHist.csv", show_col_types = FALSE))
#First day of season each nest was alive
First <- as.vector(unlist(read_csv("Data/SNPL_Nest_FirstAlive.csv", show_col_types = FALSE)))
#Last day of season each nest was alive
Last <- as.vector(unlist(read_csv("Data/SNPL_Nest_LastAlive.csv", show_col_types = FALSE)))

## Read in predator management data and expand to nest level covariate in each year (transformed to 1/0 in model code).----
predmgmt <- read_csv("Data/SNPL_PMvariables_allsites.csv", show_col_types = FALSE) %>%
  inner_join(.,firstalive[,c("Site","Year","Nest_number")],by=c("Site","Year"), multiple = "all") %>%
  pull(Totaltake)

## Create day of season covariate - days since March 1 of that year from laying until hatching or failure.----
dayseason <- as.data.frame(matrix(NA, nrow=nrow(enc.hist), ncol=ncol(enc.hist)+3, dimnames = list(c(1:nrow(enc.hist)),c("Site","First","Date",c(paste0("d",1:ncol(enc.hist)))))))
for(i in 1:nrow(dayseason)){
  dayseason[i,1] <- firstalive$Site[i]
  dayseason[i,2] <- as.character(as.Date(paste(firstalive$Year[i],"-03-01",sep=""), format = c("%Y-%m-%d")))  #have to convert to character to put date in a dateframe in a for loop
  dayseason[i,3] <- firstalive$Date[i]
  dayseason[i,4] <- length(seq(from = as.Date(dayseason$First[i]), to = firstalive$Date[i][[1]], by = 'day')) - 1  #don't include first day so subtract 1
  for(j in 5:(ncol(dayseason))){
    dayseason[i,j] <- dayseason$d1[i] + (j - 4)
  }
}
dayseason$First <- as.Date(dayseason$First)                          #convert back to date
dayseason$Date <- as.Date(dayseason$Date, origin = "1970-01-01")     #convert back to date, used lubridate::origin to find origin date
center <- function(x){
  x-mean(x)                                                          #function to center day by global mean
}
day <- dayseason %>%
  dplyr::select(!c("Site", "First", "Date")) %>%                     #remove site and survey info
  as.matrix() %>%
  center()

## Format data for analysis.----
#Total number of nests by site
nnest <- c(dim(firstalive[firstalive$Site == "Graveyard",])[1],dim(firstalive[firstalive$Site == "Leadbetter",])[1],dim(firstalive[firstalive$Site == "Midway",])[1])
#Nest number indicator by site
site <- matrix(c(1:dim(firstalive[firstalive$Site == "Graveyard",])[1],
                 rep(NA,times=(nnest[3]-nnest[1])),
                 (dim(firstalive[firstalive$Site == "Graveyard",])[1]+1):((dim(firstalive[firstalive$Site == "Graveyard",])[1]+1) + dim(firstalive[firstalive$Site == "Leadbetter",])[1] - 1),
                 rep(NA,times=(nnest[3]-nnest[2])),
                 ((dim(firstalive[firstalive$Site == "Graveyard",])[1]+1) + dim(firstalive[firstalive$Site == "Leadbetter",])[1]):(((dim(firstalive[firstalive$Site == "Graveyard",])[1]+1) + dim(firstalive[firstalive$Site == "Leadbetter",])[1]) + dim(firstalive[firstalive$Site == "Midway",])[1] - 1)),
               nrow = nnest[3], ncol = 3)
#Total sites
Site <- length(unique(firstalive$Site))
#Year indicator by nest
Year <- as.numeric(as.factor(firstalive$Year))
#Total number of years
Y <- length(unique(firstalive$Year))


#################### NEST SURVIVAL ANALYSIS ####################

## Set up model.----

#MCMC settings
nc <- 3; ni <- 10000; nt <- 1; nb <- 5000; nAdapt <- 1000

#Data and constants
jags.data <- list(enc.hist=enc.hist, nnest=nnest, First=First, Last=Last, day=day, PM=predmgmt, site=site, Site=Site, Y=Y, Year=Year)   

#Initial values
inits <- function(){
  list(
    mu = rnorm(3,0,0.0001),
    b = rnorm(3,0,0.0001)
  )
}

## MODEL W/ PRED MANAGEMENT, DAY, DAY^2, AND RANDOM EFFECT OF YEAR:

cat(file="Models/SNPLNestSurv_S(PM,day2).txt","

model{

  for(j in 1:Site){  
    #Site-specific intercept prior
    mu[j] ~ dnorm(0,0.0001)
    #Predator management and day priors
    b[j] ~ dnorm(0, 0.0001)
  }
  
  #Year-specific random effect
  for(k in 1:Y){
    epsilon[k] ~ dnorm(0, tau)
  }
  tau <- pow(sigma,-2)
  sigma ~ dunif(0,10)
  sigma2 <- pow(sigma,2)

  #likelihood
  for(j in 1:Site){
    for(i in 1:nnest[j]){
      for(t in (First[site[i,j]]+1):Last[site[i,j]]){
        enc.hist[site[i,j],t] ~ dbern(S[site[i,j],t]*enc.hist[site[i,j],t-1])
        logit(S[site[i,j],t]) <- mu[(j > 1) + 1] + b[1]*(PM[site[i,j]] > 0)*(j > 1) + b[2]*day[site[i,j],t] + b[3]*day[site[i,j],t]*day[site[i,j],t] + epsilon[Year[site[i,j]]]
      } #nocc
    } #nnest

    #derived parameters
    mean.S[j] <- 1/(1+exp(-mu[j]))  #logit transformation
  } #nsite

} ")

#Parameters to monitor
params <- c("mu","b","S","mean.S","epsilon","sigma2")

strttime <- proc.time()
## Run and save.----
out <- jagsUI("Models/SNPLNestSurv_S(PM,day2).txt", data=jags.data, inits=inits, n.chains = nc, n.burnin = nb,
              n.adapt = nAdapt, n.iter = ni, parameters.to.save = params, parallel = FALSE)
endtime <- proc.time()
(endtime - strttime)["elapsed"]/60

#Save model results
save(out, file = "Results/Nestsurv_S(PMindic,day2).RData")

############################################################


## Load data from saved model.----
# load("Results/Nestsurv_S(PMindic,day2).RData")

#Mean nest survival per study area
S_PMdat <- cbind(as.data.frame(apply(out$mean$S,1,function(x) mean(x, na.rm=TRUE))),
                 as.data.frame(ifelse(predmgmt > 0, 1, 0)),
                 as.data.frame(firstalive$Site)); colnames(S_PMdat) <- c("S","PM","Site") 
S_PMdat %>%
  group_by(Site) %>%
  summarise(Mean = mean(S, na.rm = TRUE),
            `Q2.5` = quantile(S, 0.025, na.rm = TRUE),
            `Q97.5` = quantile(S, 0.975, na.rm = TRUE))


## Plot time random effect (Supplemental Materials Figure S2).----
dplot <- data.frame(cbind(out$mean$epsilon,out$q2.5$epsilon,out$q97.5$epsilon,c(2006:2018))); colnames(dplot) <- c("epsilon","Q2.5","Q97.5","year")

S2 <- ggplot(dplot, aes(y = epsilon, x = year)) +
  geom_point(pch = 21, cex = 12, fill = "#FFFBC8") +
  geom_errorbar(aes(ymin = `Q2.5`, ymax = `Q97.5`)) +
  theme(legend.position = "none", axis.text = element_text(size=15), axis.title = element_text(size=18)) +
  ylab("Estimate") + xlab("Year")

png(filename="Results/NestSurvival_RandomEffect.png", width = 10, height = 8, units = "in", res = 300)
plot(S2)
dev.off()

## Plot nest survival estimates over years from model (Figure 2).----
#Create dataframe of results by each site and year of pred mgmt (or not)
outdf2 <- cbind(as.data.frame(c(mean(out$sims.list$S[,1:3,], na.rm=TRUE),  #GY, 2006
                                mean(out$sims.list$S[,4:5,], na.rm=TRUE),   #GY, 2007
                                mean(out$sims.list$S[,6,], na.rm=TRUE),   #GY, 2008
                                mean(out$sims.list$S[,7,], na.rm=TRUE),   #GY, 2012
                                mean(out$sims.list$S[,8:10,], na.rm=TRUE),   #GY, 2013
                                mean(out$sims.list$S[,11:15,], na.rm=TRUE),   #GY, 2014
                                mean(out$sims.list$S[,16:28,], na.rm=TRUE),   #GY, 2015
                                mean(out$sims.list$S[,29:52,], na.rm=TRUE),   #GY, 2016
                                mean(out$sims.list$S[,53:79,], na.rm=TRUE),   #GY, 2017
                                mean(out$sims.list$S[,80:111,], na.rm=TRUE),   #GY, 2018
                                mean(out$sims.list$S[,112,], na.rm=TRUE),      #LB, 2008
                                mean(out$sims.list$S[,113:115,], na.rm=TRUE),  #LB, 2009
                                mean(out$sims.list$S[,116:117,], na.rm=TRUE),  #LB, 2010
                                mean(out$sims.list$S[,118:124,], na.rm=TRUE),  #LB, 2011
                                mean(out$sims.list$S[,125:133,], na.rm=TRUE),  #LB, 2012
                                mean(out$sims.list$S[,134:142,], na.rm=TRUE),  #LB, 2013
                                mean(out$sims.list$S[,143:166,], na.rm=TRUE),  #LB, 2014
                                mean(out$sims.list$S[,167:190,], na.rm=TRUE),  #LB, 2015
                                mean(out$sims.list$S[,191:232,], na.rm=TRUE),  #LB, 2016
                                mean(out$sims.list$S[,233:242,], na.rm=TRUE),  #LB, 2017
                                mean(out$sims.list$S[,243:246,], na.rm=TRUE),  #LB, 2018
                                mean(out$sims.list$S[,247:270,], na.rm=TRUE),  #MW, 2006
                                mean(out$sims.list$S[,271:281,], na.rm=TRUE),  #MW, 2007
                                mean(out$sims.list$S[,282:297,], na.rm=TRUE),  #MW, 2008
                                mean(out$sims.list$S[,298:316,], na.rm=TRUE),  #MW, 2009
                                mean(out$sims.list$S[,317:331,], na.rm=TRUE),  #MW, 2010
                                mean(out$sims.list$S[,332:345,], na.rm=TRUE),  #MW, 2011
                                mean(out$sims.list$S[,346:361,], na.rm=TRUE),  #MW, 2012
                                mean(out$sims.list$S[,362:374,], na.rm=TRUE),  #MW, 2013
                                mean(out$sims.list$S[,375:387,], na.rm=TRUE),  #MW, 2014
                                mean(out$sims.list$S[,388:411,], na.rm=TRUE),  #MW, 2015
                                mean(out$sims.list$S[,412:445,], na.rm=TRUE),  #MW, 2016
                                mean(out$sims.list$S[,446:470,], na.rm=TRUE),  #MW, 2017
                                mean(out$sims.list$S[,471:493,], na.rm=TRUE))),  #MW, 2018
                as.data.frame(c(quantile(out$sims.list$S[,1:3,], 0.025, na.rm=TRUE),  #GY, 2006
                                quantile(out$sims.list$S[,4:5,], 0.025, na.rm=TRUE),   #GY, 2007
                                quantile(out$sims.list$S[,6,], 0.025, na.rm=TRUE),   #GY, 2008
                                quantile(out$sims.list$S[,7,], 0.025, na.rm=TRUE),   #GY, 2012
                                quantile(out$sims.list$S[,8:10,], 0.025, na.rm=TRUE),   #GY, 2013
                                quantile(out$sims.list$S[,11:15,], 0.025, na.rm=TRUE),   #GY, 2014
                                quantile(out$sims.list$S[,16:28,], 0.025, na.rm=TRUE),   #GY, 2015
                                quantile(out$sims.list$S[,29:52,], 0.025, na.rm=TRUE),   #GY, 2016
                                quantile(out$sims.list$S[,53:79,], 0.025, na.rm=TRUE),   #GY, 2017
                                quantile(out$sims.list$S[,80:111,], 0.025, na.rm=TRUE),   #GY, 2018
                                quantile(out$sims.list$S[,112,], 0.025, na.rm=TRUE),      #LB, 2008
                                quantile(out$sims.list$S[,113:115,], 0.025, na.rm=TRUE),  #LB, 2009
                                quantile(out$sims.list$S[,116:117,], 0.025, na.rm=TRUE),  #LB, 2010
                                quantile(out$sims.list$S[,118:124,], 0.025, na.rm=TRUE),  #LB, 2011
                                quantile(out$sims.list$S[,125:133,], 0.025, na.rm=TRUE),  #LB, 2012
                                quantile(out$sims.list$S[,134:142,], 0.025, na.rm=TRUE),  #LB, 2013
                                quantile(out$sims.list$S[,143:166,], 0.025, na.rm=TRUE),  #LB, 2014
                                quantile(out$sims.list$S[,167:190,], 0.025, na.rm=TRUE),  #LB, 2015
                                quantile(out$sims.list$S[,191:232,], 0.025, na.rm=TRUE),  #LB, 2016
                                quantile(out$sims.list$S[,233:242,], 0.025, na.rm=TRUE),  #LB, 2017
                                quantile(out$sims.list$S[,243:246,], 0.025, na.rm=TRUE),  #LB, 2018
                                quantile(out$sims.list$S[,247:270,], 0.025, na.rm=TRUE),  #MW, 2006
                                quantile(out$sims.list$S[,271:281,], 0.025, na.rm=TRUE),  #MW, 2007
                                quantile(out$sims.list$S[,282:297,], 0.025, na.rm=TRUE),  #MW, 2008
                                quantile(out$sims.list$S[,298:316,], 0.025, na.rm=TRUE),  #MW, 2009
                                quantile(out$sims.list$S[,317:331,], 0.025, na.rm=TRUE),  #MW, 2010
                                quantile(out$sims.list$S[,332:345,], 0.025, na.rm=TRUE),  #MW, 2011
                                quantile(out$sims.list$S[,346:361,], 0.025, na.rm=TRUE),  #MW, 2012
                                quantile(out$sims.list$S[,362:374,], 0.025, na.rm=TRUE),  #MW, 2013
                                quantile(out$sims.list$S[,375:387,], 0.025, na.rm=TRUE),  #MW, 2014
                                quantile(out$sims.list$S[,388:411,], 0.025, na.rm=TRUE),  #MW, 2015
                                quantile(out$sims.list$S[,412:445,], 0.025, na.rm=TRUE),  #MW, 2016
                                quantile(out$sims.list$S[,446:470,], 0.025, na.rm=TRUE),  #MW, 2017
                                quantile(out$sims.list$S[,471:493,], 0.025, na.rm=TRUE))),  #MW, 2018
                as.data.frame(c(quantile(out$sims.list$S[,1:3,], 0.975, na.rm=TRUE),  #GY, 2006
                                quantile(out$sims.list$S[,4:5,], 0.975, na.rm=TRUE),   #GY, 2007
                                quantile(out$sims.list$S[,6,], 0.975, na.rm=TRUE),   #GY, 2008
                                quantile(out$sims.list$S[,7,], 0.975, na.rm=TRUE),   #GY, 2012
                                quantile(out$sims.list$S[,8:10,], 0.975, na.rm=TRUE),   #GY, 2013
                                quantile(out$sims.list$S[,11:15,], 0.975, na.rm=TRUE),   #GY, 2014
                                quantile(out$sims.list$S[,16:28,], 0.975, na.rm=TRUE),   #GY, 2015
                                quantile(out$sims.list$S[,29:52,], 0.975, na.rm=TRUE),   #GY, 2016
                                quantile(out$sims.list$S[,53:79,], 0.975, na.rm=TRUE),   #GY, 2017
                                quantile(out$sims.list$S[,80:111,], 0.975, na.rm=TRUE),   #GY, 2018
                                quantile(out$sims.list$S[,112,], 0.975, na.rm=TRUE),      #LB, 2008
                                quantile(out$sims.list$S[,113:115,], 0.975, na.rm=TRUE),  #LB, 2009
                                quantile(out$sims.list$S[,116:117,], 0.975, na.rm=TRUE),  #LB, 2010
                                quantile(out$sims.list$S[,118:124,], 0.975, na.rm=TRUE),  #LB, 2011
                                quantile(out$sims.list$S[,125:133,], 0.975, na.rm=TRUE),  #LB, 2012
                                quantile(out$sims.list$S[,134:142,], 0.975, na.rm=TRUE),  #LB, 2013
                                quantile(out$sims.list$S[,143:166,], 0.975, na.rm=TRUE),  #LB, 2014
                                quantile(out$sims.list$S[,167:190,], 0.975, na.rm=TRUE),  #LB, 2015
                                quantile(out$sims.list$S[,191:232,], 0.975, na.rm=TRUE),  #LB, 2016
                                quantile(out$sims.list$S[,233:242,], 0.975, na.rm=TRUE),  #LB, 2017
                                quantile(out$sims.list$S[,243:246,], 0.975, na.rm=TRUE),  #LB, 2018
                                quantile(out$sims.list$S[,247:270,], 0.975, na.rm=TRUE),  #MW, 2006
                                quantile(out$sims.list$S[,271:281,], 0.975, na.rm=TRUE),  #MW, 2007
                                quantile(out$sims.list$S[,282:297,], 0.975, na.rm=TRUE),  #MW, 2008
                                quantile(out$sims.list$S[,298:316,], 0.975, na.rm=TRUE),  #MW, 2009
                                quantile(out$sims.list$S[,317:331,], 0.975, na.rm=TRUE),  #MW, 2010
                                quantile(out$sims.list$S[,332:345,], 0.975, na.rm=TRUE),  #MW, 2011
                                quantile(out$sims.list$S[,346:361,], 0.975, na.rm=TRUE),  #MW, 2012
                                quantile(out$sims.list$S[,362:374,], 0.975, na.rm=TRUE),  #MW, 2013
                                quantile(out$sims.list$S[,375:387,], 0.975, na.rm=TRUE),  #MW, 2014
                                quantile(out$sims.list$S[,388:411,], 0.975, na.rm=TRUE),  #MW, 2015
                                quantile(out$sims.list$S[,412:445,], 0.975, na.rm=TRUE),  #MW, 2016
                                quantile(out$sims.list$S[,446:470,], 0.975, na.rm=TRUE),  #MW, 2017
                                quantile(out$sims.list$S[,471:493,], 0.975, na.rm=TRUE))),  #MW, 2018
                as.data.frame(c(unique(subset(firstalive, Site == "Graveyard")$Year),unique(subset(firstalive, Site == "Leadbetter")$Year),unique(subset(firstalive, Site == "Midway")$Year))),
                as.data.frame(c(rep("Graveyard",times=10),rep("Leadbetter",times=11),rep("Midway",times=13)))); colnames(outdf2) <- c("Mean Survival","Q2.5","Q97.5","Year","Site")
# Add pred mgmt as a factor for plotting purposes
PM <- read_csv("Data/SNPL_PMvariables_allsites.csv", show_col_types = FALSE) %>%
  inner_join(.,firstalive[,c("Site","Year","Nest_number")],by=c("Site","Year"), multiple = "all") %>%
  dplyr::select(Site,Year,Totaltake) %>%
  group_by(Site,Year) %>%
  summarize(PMind = if_else(sum(Totaltake) > 0, 1, 0)) %>%
  pull(PMind)
outdf2$PM <- as.factor(PM)

F2 <- ggplot(outdf2, aes(x=Year,y=`Mean Survival`,fill=Site)) +
  geom_rect(data=subset(outdf2, Site == "Leadbetter"), aes(xmin = 2013-0.65, xmax = 2018+0.65, ymin = 0.88, ymax = 1), fill = "gray", alpha =0.05) +
  geom_rect(data=subset(outdf2, Site == "Midway"), aes(xmin = 2014-0.65, xmax = 2018+0.65, ymin = 0.88, ymax = 1), fill = "gray", alpha =0.05) +
  geom_errorbar(aes(ymin = Q2.5, ymax = Q97.5)) +
  geom_point(pch=21, cex=4) +
  facet_wrap(.~Site) +
  ylab(c("Mean Daily Survival")) +
  scale_fill_manual(breaks = c("Graveyard","Leadbetter","Midway"), values = c("#33bbee","#ddcc77","#009988")) +
  theme(legend.position = "none", axis.text = element_text(size=15), axis.title = element_text(size=17), legend.title = element_text(size=17), legend.text = element_text(size=15), strip.text.x = element_text(size = 19))

png(filename="Results/MeanNestSurvival_YearSite.png", width = 10, height = 8, units = "in", res = 300)
plot(F2)
dev.off()

## Number of iterations that were not NA values for a site with predator management (LB=Leadbetter, MW=Midway)
iterLB <- out$sims.list$S[,134:246,][!is.na(out$sims.list$S[,134:246,])]
iterMW <- out$sims.list$S[,375:493,][!is.na(out$sims.list$S[,375:493,])]
## Number of iterations where S[nests_pred management] at each site bigger than mean survival with no predator management at site
tempLB <- out$sims.list$S[,134:246,] - mean(out$mean$S[112:133,],na.rm=TRUE)
tempMW <- out$sims.list$S[,375:493,] - mean(out$mean$S[247:374,],na.rm=TRUE)
## Number of times where S[nests_pred management] at a site was larger than mean survival with no predator management
nonNALB <- tempLB[!is.na(tempLB)]  #subset to just iterations that were not NA values
largerLB <- nonNALB[nonNALB >= 0]
nonNAMW <- tempMW[!is.na(tempMW)]  #subset to just iterations that were not NA values
largerMW <- nonNAMW[nonNAMW >= 0]
## Proportion of non-NA iterations where S[nests_pred manageemnt] at a site was greater than mean survival with no predator management at a site
length(largerLB)/length(iterLB)
length(largerMW)/length(iterMW)

## Calculate nest survival at sites before and after predator management.----
#Create dataframe of results by each site (separate LB and MW) and years no pred mgmt and pred mgmt
outdf3 <- cbind(as.data.frame(c(mean(out$sims.list$S[,112:133,], na.rm=TRUE),    #LB, 2008-2012 (no PM)
                                mean(out$sims.list$S[,134:246,], na.rm=TRUE),    #LB, 2013-2018 (PM)
                                mean(out$sims.list$S[,247:374,], na.rm=TRUE),    #MW, 2006-2013 (no PM)
                                mean(out$sims.list$S[,375:493,], na.rm=TRUE))),  #MW, 2014-2018 (PM)
                as.data.frame(c(quantile(out$sims.list$S[,112:133,], 0.025, na.rm=TRUE),   #LB, 2008-2012 (no PM)
                                quantile(out$sims.list$S[,134:246,], 0.025, na.rm=TRUE),   #LB, 2013-2018 (PM)
                                quantile(out$sims.list$S[,247:374,], 0.025, na.rm=TRUE),   #MW, 2006-2013 (no PM)
                                quantile(out$sims.list$S[,375:493,], 0.025, na.rm=TRUE))), #MW, 2014-2018 (PM)
                as.data.frame(c(quantile(out$sims.list$S[,112:133,], 0.975, na.rm=TRUE),   #LB, 2008-2012 (no PM)
                                quantile(out$sims.list$S[,134:246,], 0.975, na.rm=TRUE),   #LB, 2013-2018 (PM)
                                quantile(out$sims.list$S[,247:374,], 0.975, na.rm=TRUE),   #MW, 2006-2013 (no PM)
                                quantile(out$sims.list$S[,375:493,], 0.975, na.rm=TRUE))), #MW, 2014-2018 (PM)
                as.data.frame(c("2008-2012","2013-2018","2006-2013","2014-2018")),
                as.data.frame(c(rep("Leadbetter", times = 2),rep("Midway", times = 2))),
                as.data.frame(c(0,1,0,1))); colnames(outdf3) <- c("Mean Survival","Q2.5","Q97.5","Year","Site","PM")

#Create dataframe of results (combined across LB and MW) and years no pred mgmt and pred mgmt
outdf4 <- cbind(as.data.frame(c(mean(out$sims.list$S[,c(112:133,247:374),], na.rm=TRUE),    #LB (2008-2012) and MW (2006-2013), no PM
                                mean(out$sims.list$S[,c(134:246,375:493),], na.rm=TRUE))),  #LB (2013-2018) and MW (2014-2018), PM
                as.data.frame(c(quantile(out$sims.list$S[,c(112:133,247:374),], 0.025, na.rm=TRUE),   #LB (2008-2012) and MW (2006-2013), no PM
                                quantile(out$sims.list$S[,c(134:246,375:493),], 0.025, na.rm=TRUE))), #LB (2013-2018) and MW (2014-2018), PM
                as.data.frame(c(quantile(out$sims.list$S[,c(112:133,247:374),], 0.975, na.rm=TRUE),   #LB (2008-2012) and MW (2006-2013), no PM
                                quantile(out$sims.list$S[,c(134:246,375:493),], 0.975, na.rm=TRUE))), #LB (2013-2018) and MW (2014-2018), PM
                as.data.frame(c(0,1))); colnames(outdf4) <- c("Mean Survival","Q2.5","Q97.5","PM")

#For the entire incubation period, no PM vs. PM impact on nest survival
(outdf4$`Mean Survival`[1])^40
(outdf4$`Mean Survival`[2])^40

## Plot date of discovery date by year by nest age by site (Supplemental Materials Figure S1).----
#Get initial survey date plus days alive at that point
S1 <- read_csv("Data/SNPL_DateNestFirstFound.csv",show_col_types = FALSE) %>%
  mutate(Date = mdy(Date)) %>%
  ggplot(., aes(x=as.numeric(as.factor(Date)), y=DaysAlive)) +
  geom_point() +
  facet_grid(Site~Year, scales = "free_x") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) + xlab(c("Date First Found"))

png(filename="Results/FirstFoundNests_YearSite.png", width = 10, height = 8, units = "in", res = 300)
plot(S1)
dev.off()

## Plot hatching dates to look for patterns in timing of broods available at each site (Supplemental Materials Figure S4).----
S4 <- firstalive %>%
  dplyr::select(c("Nest_number","Site","Year","Date")) %>%
  mutate(Month = month(Date)) %>%
  as.data.frame(.) %>%
  ggplot(., aes(x = Month)) +
  geom_histogram(bins = 10) +
  facet_wrap(c("Site","Year"), ncol = 5) +
  ylab("Nest Count") +
  theme(axis.text = element_text(size=15), axis.title = element_text(size=18), strip.text = element_text(size=15))

png(filename="Results/HatchedCounts_YearSite.png", width = 10, height = 8, units = "in", res = 300)
plot(S4)
dev.off()


