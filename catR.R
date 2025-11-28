#' ---
#' title: "catR"
#' author: "JW"
#' ---
#' 
# https://rpubs.com/fferrero/1220685
library(catR)
library(mirtCAT)

# Generate a bank of 100 items with random parameters in a 3PL model
set.seed(123)
item_bank <- genDichoMatrix(100, model = "3PL")

head(item_bank, 5)  # Show only the first 5 rows


## Dichotomous models ##
# Loading the 'tcals' parameters
data(tcals)
# Selecting item parameters only
tcals <- as.matrix(tcals[,1:4])
# Creation of five strata with equal length (17 items each)
aStratified(tcals, 5) # "increasing discrimination (a) parameters" ??
# Creation of four strata with prespecified lengths
res <- aStratified(tcals, K = c(20, 25, 10, 30))
table(res) # as expected
## Polytomous models ##
# GRM with 100 items
mat <- genPolyMatrix(100, 4, model = "GRM")
# Creation of four strata with equal length (25 items each)
aStratified(mat, 5, model = "GRM")

## Dichotomous models ##
# Loading the 'tcals' parameters
data(tcals)
# Breaking 'tcals'
breakBank(tcals)
## Polytomous models ##
# Creation of the 'cbList' list with arbitrary proportions
cbList <- list(names =c ("Audio1", "Audio2", "Written1", "Written2",
                         "Written3"), props = c(0.1, 0.2, 0.2, 0.2, 0.3))
# NRM with 100 items
mat <- genPolyMatrix(100, 4, model = "NRM", cbControl = cbList)
# Breaking 'mat'
breakBank(mat)

# for stopping rules check randomCAT() and in the simulateRespondents() functions.

# Creation of a 'stop' list with two possible rules
stop <- list(rule = c("length", "precision"), thr = c(20, 0.3))
# Example of successful 'length' rule
checkStopRule(th = 0.35, se = 0.41, N = 20, stop = stop)
# Example of successful 'precision' rule
checkStopRule(th = 0.35, se = 0.29, N = 15, stop = stop) # precision == se being less
# Example of jointly successful 'length' and 'precision' rules
checkStopRule(th = 0.35, se = 0.29, N = 20, stop = stop)
# Example without sucessfull rule
checkStopRule(th = 0.35, se = 0.31, N = 18, stop = stop)
# Creation of a short bank of available items under 2PL
it <- genDichoMatrix(items = 5, model = "2PL", seed = 1)
# Computation of maximum information at ability level 0.35
maxI <- max(Ii(0.35, it)$Ii)
# Creation of a 'stop' list with four possible rules and too large threshold for 'minInfo'
stop <- list(rule = c("length", "precision", "classification", "minInfo"),
             thr = c(20, 0.3, 1, maxI-0.01), alpha = 0.05)
# Example with sucessfull 'classification' rule only
checkStopRule(th = 0.35, se = 0.31, N = 18, it = it, stop = stop)
# Creation of a 'stop' list with four possible rules and too large threshold for 'minInfo'
stop <- list(rule = c("length", "precision", "classification", "minInfo"),
             thr = c(20, 0.3, 1, maxI+0.01), alpha = 0.05)
# Example with sucessfull 'minInfo' rule only
checkStopRule(th = 0.35, se = 0.55, N = 18, it = it, stop = stop)

## Dichotomous models ##
# Loading the 'tcals' parameters
data(tcals)
# Selecting item parameters only
tcals <- as.matrix(tcals[,1:4])
# Creation of a response pattern (tcals item parameters,
# true ability level 0)
set.seed(1)
x <- genPattern(0, tcals)
# EAP estimation, standard normal prior distribution
eapEst(tcals, x)
# EAP estimation, uniform prior distribution upon range [-2,2]
eapEst(tcals, x, priorDist = "unif", priorPar = c(-2, 2)) # outputs ability estimate

# EAP estimation, standard normal prior distribution
th <- eapEst(tcals, x)
c(th, eapSem(th, tcals, x)) # returns the estimated standard error of the ability estimate
# EAP estimation, uniform prior distribution upon range [-2,2]
th <- eapEst(tcals, x, priorDist = "unif", priorPar = c(-2, 2))
c(th, eapSem(th, tcals, x, priorDist = "unif", priorPar=c(-2, 2)))
# EAP estimation, Jeffreys' prior distribution
th <- eapEst(tcals, x, priorDist = "Jeffreys")
c(th, eapSem(th, tcals, x, priorDist = "Jeffreys"))

# Expected Posterior Variance (EPV) used for selecting the next item ...
