library(mirtCAT)
library(mirt)
library(catR)


set.seed(123)
N_items <- 300
N_persons <- 100

# using catR
item_bank <- genDichoMatrix(N_items, model = "2PL")
thetas <- rnorm(N_persons)
responses <- genPattern(th = thetas, it = item_bank)
itemnames <- paste0('Item_', 1:N_items)
colnames(responses) <- itemnames

# Simulate using catR
# Creation of a starting list with three theta values
start <- list(theta = -1:1, randomesque = 5)
# Creation of 'test' list: maximum likelihood estimation and
# progressive method
test <- list(method = "ML", itemSelect = "progressive")
# Creation of a stopping rule: precision criterion, standard
# error to be reached 0.3
stop <- list(rule = "precision", thr = 0.3)
# Creation of 'final' list: ML estimation of final ability
final <- list(method = "ML")
# Default CAT generations, output not saved
res <- simulateRespondents(thetas = thetas,
                    itemBank = item_bank, 
                   responsesMatrix = responses,
                   start = start, test = test, stop = stop,
                   final = final)
plot(res)

# simulate using mirtCAT
d = -item_bank$a * item_bank$b
item_bank_mirt <- data.frame(a1 = item_bank$a, d)
mod <- generate.mirt_object(item_bank_mirt, itemtype='2PL')
