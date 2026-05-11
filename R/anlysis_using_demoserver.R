##############################################
## R-code for analysing data in tables
## lungA and lungB in project Poisson_reg
## at https://opal-demo.obiba.org/
##
## This code is used in the manuscript
## Federated time-to-event data analysis using piecewise exponential regression
## in DataSHIELD
##
################################################################################

# load the required packages
library(dsBaseClient)
library(DSOpal)
library(dsTidyverseClient)

# Connect to the server as if the datasets were at different centres
builder <- DSI::newDSLoginBuilder()
builder$append(server = "Cohort A",  
               url = "https://opal-demo.obiba.org/",
               user ='dsuser1',
               password="P@ssw0rd",
               table="Poisson_reg.lung_A")
builder$append(server = "Cohort B",  
               url = "https://opal-demo.obiba.org/",
               user ='dsuser2',
               password="P@ssw0rd",
               table="Poisson_reg.lung_B")
logindata <- builder$build()
con <- datashield.login(logins=logindata, assign=TRUE)

# Try to split the follow-up in intervals of length 100
ds.lexis(data="D",
         intervalWidth = 100,
         idCol = "D$id",
         entryCol = "D$entryTime",
         exitCol = "D$time",
         statusCol = "D$status",
         expandDF = "D_lexis")

# The command failed
datashield.errors()

# The command failed because at least one interval has too few events
# Get a summary of the event times by plotting a histogram
# Start with extracting the events
ds.dataFrameSubset(df.name = "D", V1.name = "D$status", V2.name="1",
                   Boolean.operator = "==", newobj = "DF_events")
# Then produce the histogram of the event times
ds.histogram("DF_events$time")

# Try narrower intervals in the beginning and broader at the end of the
# follow-up where there are fewer events

brks <- c(30, 60, 90, 120, 180, 210, 240, 270, 300, 330, 540, 620, 710)
interval_lengths <- brks[-1] - brks[-length(brks)]
ds.lexis(data="D",
         intervalWidth = interval_lengths,
         idCol = "D$id",
         entryCol = "D$entryTime",
         exitCol = "D$time",
         statusCol = "D$status",
         expandDF = "D_lexis")
ds.dim("D_lexis")

# period as factor and add to the dataset
ds.asFactor(input.var.name = "D_lexis$TIME.PERIOD",
            newobj.name = "interval")
ds.dataFrame(x="interval", newobj = "interval")
ds.bind_cols(to_combine = list(D_lexis, interval),
             newobj = "D_lexis")


# log of follow up to be used as offset
ds.log("D_lexis$SURVTIME", newobj = "log.surv")

# fit the model
fit.ds <- ds.glm(formula = CENSOR ~ 0 + interval + age + sex,
                 data = "D_lexis",
                 family = "poisson",
                 offset = "log.surv")


fit.ds$coefficients

# logout from the servers
datashield.logout(con)
