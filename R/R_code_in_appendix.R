#
# R-code provided in the Appendix to the paper B.Svennblad, B. Delcoigne, 
# P.Burton and D. Avraam: Federated time-to-event data
# analysis using piecewise exponential regression in DataSHIELD
#
# We used R version 4.4.3 (2025-02-28 ucrt)
# survival_3.8-6
# Epi_2.65
# DSLite_1.4.1
# dsBaseClient_6.3.5
# dsBase_6.3.5
# dsTidyverse_1.2.1
# dsTidyverseClient_1.1.0

###################################################################################
# load packages

library(survival)
library(Epi)

library(DSLite)
library(dsBaseClient)
library(dsBase)
# for data management using dataSHIELD
library(dsTidyverse)
library(dsTidyverseClient)

#--------------------------------------------------------------
# lung data
# select variables time, status, age, sex and ph.ecog
lung <- lung[, c("time", "status", "age", "sex", "ph.ecog")]

# change to binary variables
lung$status <- factor(lung$status, levels=c(1,2), 
                      labels=c("alive", "dead"))
lung$status_logical <- (lung$status=="dead")
lung$sex <- factor(lung$sex, levels=c(1,2), 
                   labels = c("male", "female"))

# rename age variable
names(lung)[names(lung)=="age"] <- "age.baseline"

# create a PID
lung$id.lung <- seq_len(nrow(lung))

# entry time 0 for all individuals
lung$entryTime <- 0
# split data horisontally into two parts
set.seed(seed=123)  # to make the results reproducible
# sample 50% of the rows
ind <- sample.int(n=nrow(lung), 
                  size = floor(nrow(lung)*0.5),
                  replace = F)
# the sampled rows will be cohort A,
# create a cohortspecific id
lung_A <- lung[ind,]
lung_A$id <- seq_len(nrow(lung_A))
# the rest of the rows will be cohort B
lung_B <- lung[setdiff(seq_len(nrow(lung)), ind),]
lung_B$id <- seq_len(nrow(lung_B))


#----------------------------------------------------------
# nickel data
data(nickel)
nickel$lung.cancer <- ifelse(nickel$icd %in% c(162, 163),
                             1, 0)
nickel$id.nickel <- seq_len(nrow(nickel))
# select 40% of the observations to one cohort
set.seed(seed=1234)  # to make the results reproducible
row.nr <- sample(seq_len(nrow(nickel)),
                 size=ceiling(0.4*nrow(nickel)),
                 replace=F)

# select the corresponding rows as cohort A
cohort_A <- nickel[row.nr,]
# create new cohort specific identification numbers
cohort_A$individ <- seq_len(nrow(cohort_A))

# the rest of the observations to another cohort
cohort_B <- nickel[setdiff(seq_len(nrow(nickel)),
                           row.nr),]
cohort_B$individ <- seq_len(nrow(cohort_B))

#----------------------------------------------------
# create virtual servers
dslite.server <- newDSLiteServer(tables=list(lungA = lung_A,
                                             lungB = lung_B,
                                             nickelA = cohort_A, 
                                             nickelB = cohort_B),
                        config = DSLite::defaultDSConfiguration(
                        include=c("dsBase", "dsTidyverse")))



#------------------------------------------------------------
## Analysing the lung data (single time scale) 

#############################################################
# pooled data, locally stored
#############################################################
# define the lexis object
lung.lexis <- Lexis(exit = list(myTs = time),
                    exit.status = status,
                    data=lung)
# split follow-up

split.lexis <- splitLexis(lung.lexis,
                          breaks = c(60, 180, 250, 325, 540, 620, 
                                     710),
                          time.scale = "myTs")

# period
split.lexis$interval <- timeBand(split.lexis, "myTs", 
                                 type = "factor")

# analyse
fit.pooled <- glm(lex.Xst=="dead" ~ 0 + interval + age.baseline + 
                    sex + offset(log(lex.dur)), 
                  family=poisson(), 
    data=split.lexis)

#################################################################
## federated data
#################################################################

options(datashield.errors.print = TRUE)
# connect to the lung data
builder <- DSI::newDSLoginBuilder()
builder$append(server = "server1", 
               url = "dslite.server", 
               table = "lungA", 
               driver = "DSLiteDriver")
builder$append(server = "server2", 
               url = "dslite.server", 
               table = "lungB", 
               driver = "DSLiteDriver")
logindata.dslite.tutorial <- builder$build()

conns <- datashield.login(logindata.dslite.tutorial, 
                          assign=T, 
                          symbol = "lungData")

# define interval lengths
brks <- c(60, 180, 250, 325, 540, 620, 710)
intervalLengths <- c(brks[1], brks[-1]-brks[-length(brks)])

# split follow up
ds.lexis(data="lungData",
         intervalWidth = intervalLengths,
         idCol = "lungData$id.lung",
         entryCol = "lungData$entryTime",
         exitCol = "lungData$time",
         statusCol = "lungData$status_logical",
         expandDF = "lungData.split",
         datasources=conns)

# period as factor
ds.asFactor(input.var.name = "lungData.split$TIME.PERIOD",
            newobj.name = "interval")
ds.dataFrame(x="interval", newobj = "interval")
ds.bind_cols(to_combine = list(lungData.split, interval),
             newobj = "lungData.split")

# log of follow up to be used as offset
ds.log("lungData.split$SURVTIME",
       newobj = "log.surv")

fit.ds <- ds.glm(formula = CENSOR ~ 0 + interval + age.baseline + 
                   sex,
                 data = "lungData.split",
                 family = "poisson",
                 offset = "log.surv")


datashield.logout(conns)

###############################################################
# compare point estimates
###############################################################
cbind(fit.pooled$coefficients, fit.ds$coefficients[,"Estimate"])


#-------------------------------------------------------------

###########################################################>
## Analysing the nickel dataset (two time scales)

#################################################################
# pooled data
#################################################################

# define the lexis object
nickel.lexis <- Lexis(entry = list("age"=agein, 
                                   "tfe"=agein-age1st),
                      exit = list("age" = ageout),
                      exit.status = lung.cancer,
                      id = id.nickel,
                      data=nickel)
# split follow-up
age.breaks <- seq(40, 80, 10)
nicS1 <- splitLexis(nickel.lexis, "age", breaks=age.breaks)
tfe.breaks <- c(20, 30)
nicS2 <- splitLexis(nicS1, "tfe", breaks = tfe.breaks)

# periods as categorical variables
nicS2$age.cat <- timeBand(nicS2, "age", type="factor")
nicS2$tfe.cat <- timeBand(nicS2, "tfe", type="factor")

fit.pooled <- glm(lex.Xst ~ age.cat + tfe.cat + 
                    offset(log(lex.dur)),
                  family=poisson(), data=nicS2,
                  subset=(age >= 40))

################################################################
# federated data
###############################################################

builder <- DSI::newDSLoginBuilder()
builder$append(server = "server1", 
               url = "dslite.server", 
               table = "nickelA", 
               driver = "DSLiteDriver")
builder$append(server = "server2", 
               url = "dslite.server", 
               table = "nickelB", 
               driver = "DSLiteDriver")
logindata.dslite.tutorial <- builder$build()

conns <- datashield.login(logindata.dslite.tutorial, 
                          assign=T, 
                          symbol = "nickelData")

# split according to time scale age
age.breaks <- seq(40, 80, 10)
age.intervals <- c(age.breaks[1], 
               age.breaks[-1]-age.breaks[-length(age.breaks)])

ds.lexis(data="nickelData",
         intervalWidth = age.intervals,
         idCol = "nickelData$id.nickel",
         entryCol = "nickelData$agein",
         exitCol = "nickelData$ageout",
         statusCol = "nickelData$lung.cancer",
         expandDF = "nickelData.age",
         datasources=conns)

# create a vector of age at period start
ds.case_when(
  tidy_expr = list(
    nickelData.age$TIME.PERIOD==1 ~ 0,
    nickelData.age$TIME.PERIOD==2 ~ 40,
    nickelData.age$TIME.PERIOD==3 ~ 50,
    nickelData.age$TIME.PERIOD==4 ~ 60,
    nickelData.age$TIME.PERIOD==5 ~ 70,
    nickelData.age$TIME.PERIOD==6 ~ 80
  ),
  newobj = "interval_start"
)
ds.dataFrame("interval_start", newobj = "interval_start")

# start within period or at the period start
ds.if_else(condition = list(
  nickelData.age$agein > interval_start),
  1, 
  0,
newobj = "age_as_start")
ds.dataFrame("age_as_start", newobj = "age_as_start")


# add to the data frame
ds.bind_cols(to_combine=list(nickelData.age, interval_start, 
                             age_as_start),
             newobj = "nickelData.age")

#  calculate tfe_in
ds.mutate(df.name="nickelData.age",
          tidy_expr = list(age_interval_start = 
                             age_as_start * agein + (1-age_as_start)*interval_start,
                           tfe_in = age_interval_start - age1st),
          newobj = "nickelData.age")

# calculate tfe_out
ds.mutate(df.name="nickelData.age",
          tidy_expr = list(tfe_out = tfe_in + SURVTIME),
          newobj = "nickelData.age")

ds.rename(df.name = "nickelData.age",
          tidy_expr = list(age.period = TIME.PERIOD,
                           event = CENSOR,
                           age.id = UID.expanded),
          newobj = "nickelData.age")

# split along time scale tfe
tfe.brks <- c(20, 30)
tfe.intervals <- c(tfe.brks[1], 
                   tfe.brks[-1] - tfe.brks[-length(tfe.brks)])

ds.lexis(data="nickelData.age",
         intervalWidth = tfe.intervals,
         idCol = "nickelData.age$age.id",
         entryCol = "nickelData.age$tfe_in",
         exitCol = "nickelData.age$tfe_out",
         statusCol = "nickelData.age$event",
         expandDF = "nickelData.age.tfe",
         datasources=conns)

# subset where age.period = 1 excluded
ds.dataFrameSubset(df.name = "nickelData.age.tfe",
                   V1.name = "nickelData.age.tfe$age.period",
                   V2.name = "1",
                   Boolean.operator = '>', 
                   newobj = "nickel.sub")

# age and time period as factors
ds.asFactor(input.var.name = "nickel.sub$age.period",
            newobj.name = "age.cat")
ds.dataFrame(x="age.cat", newobj = "age.cat")

ds.asFactor(input.var.name = "nickel.sub$TIME.PERIOD",
            newobj.name = "tfe.cat")
ds.dataFrame(x="tfe.cat", newobj = "tfe.cat")

ds.bind_cols(to_combine = list(nickel.sub, age.cat, tfe.cat),
             newobj = "nickel.sub")

# log of followup to be used as offset
ds.log("nickel.sub$SURVTIME",
       newobj = "log.surv")

fit.ds <- ds.glm(formula=CENSOR ~ age.cat + tfe.cat,
                 data="nickel.sub",
                 family="poisson",
                 offset="log.surv")

datashield.logout(conns)

###############################################################
# compare point estimates
###############################################################

cbind(fit.pooled$coefficients, fit.ds$coefficients[,"Estimate"])



cbind(fit.pooled$coefficients, fit.ds$coefficients[,"Estimate"])

