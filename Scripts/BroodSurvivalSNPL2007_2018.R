## Western Snowy Plover (Anarhynchus nivosus) brood survival analysis
## Modified code from Lukacs et al. (2004, The Condor 106:926-931)

rm(list = ls())

## Necessary libraries.----
library(tidyverse); library(jagsUI); library(ggplot2); library(lubridate)

## Read in plover observation data.----
#Brood information (with chick counts - will get simplified to 1/0)
firstocc <- read_csv("Data/SNPL_BroodInfo_20072018.csv", show_col_types = FALSE) %>%
  mutate(`Hatch Date` = mdy(`Hatch Date`))

#Keep only observation column of encounter histories
obs <- firstocc %>%
  dplyr::select(d0:d35)

## Read in predator management data and expand to nest level covariate in each year (transformed to 1/0 in model code).----
predmgmt <- read_csv("Data/SNPL_PMvariables_allsites.csv", show_col_types = FALSE) %>%
  inner_join(.,firstocc[,c("Site","Year","Brood #")],by=c("Site","Year"), multiple = "all") %>%
  filter(Year != 2006) %>%   #no brood monitoring in 2006, start analysis in 2007
  pull(Totaltake)

## Create day of season covariate - days since April 1 of that year of hatch date and then each day post-hatching.----
dayseason <- as.data.frame(matrix(NA, nrow=nrow(obs), ncol=ncol(obs)+3, dimnames = list(c(1:nrow(obs)),c("Site","First","HatchDate",paste0("d",0:35)))))
for(i in 1:nrow(dayseason)){
  dayseason[i,1] <- firstocc$Site[i]
  dayseason[i,2] <- as.character(as.Date(paste(firstocc$Year[i],"-04-01",sep=""), format = c("%Y-%m-%d")))  #have to convert to character to put date in a dateframe in a for loop
  dayseason[i,3] <- firstocc$`Hatch Date`[i]
  dayseason[i,4] <- length(seq(from = as.Date(dayseason$First[i]), to = firstocc$`Hatch Date`[i][[1]], by = 'day')) - 1  #don't include first day so subtract 1
  for(j in 5:ncol(dayseason)){
    dayseason[i,j] <- dayseason$d0[i] + (j - 4)
  }
}
dayseason$First <- as.Date(dayseason$First)                                #convert back to date
dayseason$HatchDate <- as.Date(dayseason$HatchDate, origin = "1970-01-01") #convert back to date, used lubridate::origin to find origin date
center <- function(x){
  x-mean(x)                                                                #function to center day by global mean
}
day <- dayseason %>%
  dplyr::select(!c("Site", "First", "HatchDate")) %>%                      #remove site and survey info
  as.matrix() %>%  
  center()

## Format data for analysis.----
#Format encounter histories
EH <- matrix(as.numeric(unlist(obs)), ncol=ncol(obs), nrow=nrow(obs))
#left censor counts to max count for cases of adoptions
EH[4,c(1:2)] <- NA
EH[44,c(1,6)] <- NA
#Number of broods at each site
nbrood <- c(dim(firstocc[firstocc$Site == "Graveyard",])[1],dim(firstocc[firstocc$Site == "Leadbetter",])[1],dim(firstocc[firstocc$Site == "Midway",])[1])
#Max number of survey occasions
nocc <- ncol(EH)
#Indicator on when to start encounter history (all nests start on occasion 1 except for occasions of adoptions [4 and 44])
f <- c(rep(1, 3),3,rep(1,39),10,rep(1,116)) 
#Brood number indicator by site
site <- matrix(c(1:dim(firstocc[firstocc$Site == "Graveyard",])[1],
                 rep(NA,times=11),
                 (dim(firstocc[firstocc$Site == "Graveyard",])[1]+1):((dim(firstocc[firstocc$Site == "Graveyard",])[1]+1) + dim(firstocc[firstocc$Site == "Leadbetter",])[1] - 1),
                 ((dim(firstocc[firstocc$Site == "Graveyard",])[1]+1) + dim(firstocc[firstocc$Site == "Leadbetter",])[1]):(((dim(firstocc[firstocc$Site == "Graveyard",])[1]+1) + dim(firstocc[firstocc$Site == "Leadbetter",])[1]) + dim(firstocc[firstocc$Site == "Midway",])[1] - 1),
                 rep(NA,times=9)), 
               nrow = 60, ncol = 3)
#Site indicator for each brood
Site <- as.numeric(as.factor(firstocc$Site))
#Total sites
S <- length(unique(firstocc$Site))
#Year indicator for each brood
Year <- as.numeric(as.factor(firstocc$Year))
#Total number of years
Y <- length(unique(firstocc$Year))


#################### BROOD SURVIVAL ANALYSIS ####################

## Set up model.----

#MCMC settings
nc <- 3; ni <- 15000; nt <- 20; nb <- 6000; nAdapt <- 1000

#Data and constants
jags.data <- list(y=EH, f=f, nbrood=nbrood, nocc=nocc, day=day, PM=predmgmt, site=site, S=S)

#Initial values
z <- matrix(apply(EH, 1, max, na.rm=TRUE),nrow=nrow(EH),ncol=ncol(EH))    # z is partially observed, so has to agree with y, use max count for each brood
z[,1] <- NA          # truth is first observed occasion for EH
z[4,c(2:3)] <- NA    # adoption occurred on third occasion
z[44,c(2:10)] <- NA  # adoption occurred on tenth occasion

inits <- function(){
  list(
    z = z,
    pi = rnorm(3),
    p = 0.8
  ) 
}


## MODEL W/ PRED MANAGEMENT, DAY, AND DAY^2:

cat(file="Models/SNPLBroodSurv_phi(PM,day2)p(.).txt","
model{

  #Detection prior
  p ~ dunif(0,1)
  
  for(j in 1:S){
    #Site-specific intercept prior
    pi[j] ~ dnorm(0,0.001)
    #Predator management and day priors
    a[x] ~ dnorm(0,0.001)
  }
  
  for(j in 1:S){
    for(i in 1:nbrood[j]){
      for(t in f[site[i,j]]:(nocc-1)){
        logit(phi[site[i,j],t]) <- pi[(j > 1) + 1] + a[1]*(PM[site[i,j]] > 0)*(j > 1) + a[2]*day[site[i,j],t] + a[3]*day[site[i,j],t]*day[site[i,j],t]
      }#nocc
    }#nbrood

    #likelihood
    for(i in 1:nbrood[j]){
      z[site[i,j],f[site[i,j]]] <- y[site[i,j],f[site[i,j]]]                #truth on occasion 1
      for(t in (f[site[i,j]]+1):nocc){                                      #occasion 2 through last occasion state
        z[site[i,j],t] ~ dbin( mu1[site[i,j],t], z[site[i,j],t-1] )         #truth based on previous count and survival probability
        mu1[site[i,j],t] <- phi[site[i,j],t-1] * (z[site[i,j],t-1] > 0)
        y[site[i,j],t] ~ dbin( mu2[site[i,j],t], z[site[i,j],t] )           #observations conditional on true count and detection probability
        mu2[site[i,j],t] <- p * (z[site[i,j],t] > 0)
      }#nocc
    }#nbrood

    #derived parameters
    mean.phi[j] <- 1/(1+exp(-pi[j]))        #logit transformation
    
  }#nsite
  
} ")

#Parameters to monitor
params <- c("p","pi","a","phi","mean.phi")

strttime <- proc.time()
## Run and save.----
out <- jagsUI("Models/SNPLBroodSurv_phi(PM,day2)p(.).txt", data=jags.data, inits=inits, n.chains = nc, n.burnin = nb, 
              n.adapt = nAdapt, n.iter = ni, parameters.to.save = params, parallel = FALSE)
endtime <- proc.time()
(endtime - strttime)["elapsed"]/60

#Save model results
save(out, file = "Results/Broodsurv_phi(PM,day2)p(.).RData")

############################################################

## Load data from saved model.----
# load("Results/Broods/Lukacs_phi(PMindic,day2)p(.).RData")

#Mean brood survival per study area
S_PMdat <- cbind(as.data.frame(apply(out$mean$phi,1,function(x) mean(x, na.rm=TRUE))),as.data.frame(predmgmt),as.data.frame(Site)); colnames(S_PMdat) <- c("S","PM","Site")

S_PMdat %>%
  group_by(Site) %>%
  summarise(Mean = mean(S, na.rm = TRUE),
            `Q2.5` = quantile(S, 0.025, na.rm = TRUE),
            `Q97.5` = quantile(S, 0.975, na.rm = TRUE))


## Plot brood survival estimates over days from model (Figure 3).----
#Create dataframe of results by each site by pred mgmt (or not)
outdfA <- cbind(apply(out$sims.list$phi[,1:49,], 3, function(x) mean(x, na.rm=TRUE)),
                apply(out$sims.list$phi[,1:49,], 3, function(x) quantile(x, 0.025, na.rm=TRUE)),
                apply(out$sims.list$phi[,1:49,], 3, function(x) quantile(x, 0.975, na.rm=TRUE)),
                as.data.frame(rep("Graveyard",times=35)),
                as.data.frame(rep(0,times=35))); colnames(outdfA) <- c("MeanPhi","Q2.5","Q97.5","Site","PM")
outdfB1 <- cbind(apply(out$sims.list$phi[,50:61,], 3, function(x) mean(x, na.rm=TRUE)),
                apply(out$sims.list$phi[,50:61,], 3, function(x) quantile(x, 0.025, na.rm=TRUE)),
                apply(out$sims.list$phi[,50:61,], 3, function(x) quantile(x, 0.975, na.rm=TRUE)),
                as.data.frame(rep("Leadbetter",times=35)),
                as.data.frame(rep(0,times=35))); colnames(outdfB1) <- c("MeanPhi","Q2.5","Q97.5","Site","PM")
outdfB2 <- cbind(apply(out$sims.list$phi[,62:109,], 3, function(x) mean(x, na.rm=TRUE)),
                apply(out$sims.list$phi[,62:109,], 3, function(x) quantile(x, 0.025, na.rm=TRUE)),
                apply(out$sims.list$phi[,62:109,], 3, function(x) quantile(x, 0.975, na.rm=TRUE)),
                as.data.frame(rep("Leadbetter",times=35)),
                as.data.frame(rep(1,times=35))); colnames(outdfB2) <- c("MeanPhi","Q2.5","Q97.5","Site","PM")
outdfC1 <- cbind(apply(out$sims.list$phi[,110:128,], 3, function(x) mean(x, na.rm=TRUE)),
                 apply(out$sims.list$phi[,110:128,], 3, function(x) quantile(x, 0.025, na.rm=TRUE)),
                 apply(out$sims.list$phi[,110:128,], 3, function(x) quantile(x, 0.975, na.rm=TRUE)),
                 as.data.frame(rep("Midway",times=35)),
                 as.data.frame(rep(0,times=35))); colnames(outdfC1) <- c("MeanPhi","Q2.5","Q97.5","Site","PM")
outdfC2 <- cbind(apply(out$sims.list$phi[,129:160,], 3, function(x) mean(x, na.rm=TRUE)),
                 apply(out$sims.list$phi[,129:160,], 3, function(x) quantile(x, 0.025, na.rm=TRUE)),
                 apply(out$sims.list$phi[,129:160,], 3, function(x) quantile(x, 0.975, na.rm=TRUE)),
                 as.data.frame(rep("Midway",times=35)),
                 as.data.frame(rep(1,times=35))); colnames(outdfC2) <- c("MeanPhi","Q2.5","Q97.5","Site","PM")

newdf <- rbind(outdfA,outdfB1,outdfB2,outdfC1,outdfC2)
newdf$PM<- as.factor(newdf$PM)
newdf$Day <- rep(1:35,times=5)
newdf$PMSite <- ifelse(newdf$PM == 1 & newdf$Site == "Leadbetter", "LB1",
                       ifelse(newdf$PM == 0 & newdf$Site == "Leadbetter", "LB2",
                       ifelse(newdf$PM == 1 & newdf$Site == "Midway", "MW1",
                       ifelse(newdf$PM == 0 & newdf$Site == "Midway", "MW2",
                       ifelse(newdf$PM == 0 & newdf$Site == "Graveyard", "GY", 9999)))))

F3 <- ggplot(newdf, aes(x=Day,y=MeanPhi,fill=PMSite,group=PM)) +
  geom_ribbon(aes(ymin = Q2.5, ymax = Q97.5, color=PMSite), alpha=0.2, outline.type = "both") +
  geom_point(aes(shape=PM), cex=3) +
  scale_shape_manual(values=c(21, 24)) +
  facet_wrap(.~Site) +
  scale_fill_manual(breaks = c("GY","LB1","LB2","MW1","MW2"), values = c("#33bbee","#8c7e3a","#ddcc77","#016359","#009988")) +
  scale_color_manual(breaks = c("GY","LB1","LB2","MW1","MW2"), values = c("#33bbee","#8c7e3a","#ddcc77","#016359","#009988")) +
  theme(legend.position = "none", axis.text = element_text(size=19), axis.title = element_text(size=21), legend.title = element_text(size=21), legend.text = element_text(size=19), strip.text.x = element_text(size = 23)) +
  ylab("Mean Brood Survival")

png(filename="Results/MeanBroodSurvival_Site.png", width = 20, height = 10, units = "in", res = 300)
plot(F3)
dev.off()

## Number of iterations that were not NA values for a site with predator management
iterLB <- out$sims.list$phi[,62:109,][!is.na(out$sims.list$phi[,62:109,])]
iterMW <- out$sims.list$phi[,129:160,][!is.na(out$sims.list$phi[,129:160,])]
## Number of iterations where S[nests_pred management] at each site bigger than mean survival with no predator management at site
tempLB <- out$sims.list$phi[,62:109,] - mean(out$mean$phi[50:61,],na.rm=TRUE)
tempMW <- out$sims.list$phi[,129:160,] - mean(out$mean$phi[110:128,],na.rm=TRUE)
## Number of times where S[nests_pred management] at a site was larger than mean survival with no predator management
nonNALB <- tempLB[!is.na(tempLB)]  #subset to just iterations that were not NA values
largerLB <- nonNALB[nonNALB >= 0]
nonNAMW <- tempMW[!is.na(tempMW)]  #subset to just iterations that were not NA values
largerMW <- nonNAMW[nonNAMW >= 0]
## Proportion of non-NA iterations where S[nests_pred management] at a site was less than mean survival with no predator management at a site
1-length(largerLB)/length(iterLB)
1-length(largerMW)/length(iterMW)
