library(mirtCAT)
library(mirt)
library(catR)
library(dplyr)
library(ggplot2)

N_items <- 300
N_persons <- 100
stop_SE <- 0.3
rounds <- 10

# Set up item bank for catR
item_bank <- genDichoMatrix(N_items, model = "2PL")
# set up item bank for mirtCAT
d = -item_bank$a * item_bank$b
item_bank_mirt <- data.frame(a1 = item_bank$a, d)
mod <- generate.mirt_object(item_bank_mirt, itemtype='2PL')
#coef(mod, simplify = TRUE)
itemnames <- paste0('Item_', 1:N_items)

res_mirtCAT <- list()
res_catR <- list()
for (round in 1:rounds){
  set.seed(round)
  message("Start round: ", round)
  # Set up true ability 
  thetas <- rnorm(N_persons)
  # Simulate responses
  responses <- genPattern(th = thetas, it = item_bank)
  colnames(responses) <- itemnames
  
  # Simulate using mirtCAT ________________________________
  
  design <- list(
    min_SEM = stop_SE  # minimum standard error or measurement to be reached for the latent traits (thetas) before the test is stopped
  )
  
  start_mirtCAT <- Sys.time()
  res_mirtCAT[[round]] <- mirtCAT(
    mo = mod,
    local_pattern = responses,
    #preCAT = list(min_items = 1, max_items = 2, method = "EAP"), # use a random item to get initial ability estimate
    start_item = sample(1:N_items, N_persons, replace = TRUE),
    criteria = "MI",  
    method = "EAP",     
    design = design
  )
  end_mirtCAT <- Sys.time()
  
  # person results
  results_mirtCAT <- data.frame(
    theta_true = thetas,
    theta_est = sapply(res_mirtCAT[[round]], function(x) x$thetas),
    SE = sapply(res_mirtCAT[[round]], function(x) x$SE_thetas),
    items_answered = sapply(res_mirtCAT[[round]], function(x) length(x$items_answered))
  ) %>% 
    mutate(terminate_successfully = ifelse(items_answered < N_items & SE < stop_SE, 1, 0))
  # exposure rate
  administered <- matrix(FALSE, nrow = N_persons, ncol = N_items)
  colnames(administered) <- paste0("Item_", 1:N_items)
  for (i in 1:N_persons) {
    administered[i, res_mirtCAT[[round]][[i]]$items_answered] <- TRUE
  }
  item_counts <- colSums(administered)
  res_mirtCAT[[round]]$terminate_successfully <- mean(results_mirtCAT$terminate_successfully)
  res_mirtCAT[[round]]$time <- end_mirtCAT - start_mirtCAT
  res_mirtCAT[[round]]$theta_est <- results_mirtCAT$theta_est
  res_mirtCAT[[round]]$theta_true <- results_mirtCAT$theta_true
  res_mirtCAT[[round]]$test_length <- results_mirtCAT$items_answered
  res_mirtCAT[[round]]$exposure_rates <- item_counts / N_persons
  
  # Simulate using catR ________________________________
  # Creation of 'test' list: expected a posteriori estimation and
  # maximum Fisher information method
  test <- list(method = "EAP", itemSelect = "MFI")
  # Creation of a stopping rule: precision criterion, standard
  # error to be reached 0.3
  stop <- list(rule = "precision", thr = stop_SE)
  # Creation of 'final' list: ML estimation of final ability
  final <- list(method = "EAP")
  # Default CAT generations, output not saved
  res_catR[[round]] <- simulateRespondents(thetas = thetas,
                                           itemBank = item_bank, 
                                           responsesMatrix = responses,
                                           #start = list(nrItems = 1, seed = 1), # start with randomly selected 5 items
                                           start = list(theta = 0, randomesque = N_items), # Randomly choose the first item to start
                                           test = test, 
                                           stop = stop,
                                           final = final)
  item_cols <- grep("items.administrated", names(res_catR[[round]]$responses.df))
  res_catR[[round]]$items_all <- res_catR[[round]]$responses.df[, item_cols]
  res_catR[[round]]$test_length <- apply(res_catR[[round]]$items_all, 1, function(x) sum(x != -99))
}
save(res_mirtCAT, file = "res_mirtCAT.RData")
save(res_catR, file = "res_catR.RData")

prop_compare <- data.frame(
  mirtCAT = sapply(res_mirtCAT, function(x) x$terminate_successfully),
  catR = sapply(res_catR, function(x) sum(x$thrOK)/length(x$thrOK)),
  Round = seq(1:rounds)
) %>% 
  pivot_longer(cols = c("mirtCAT", "catR"),
               names_to = ("Package"),
               values_to = "Prop")
# Bar chart showing proportion tests terminated at each round
ggplot(prop_compare, aes(x = Round, y = Prop, fill = Package)) +
  geom_col(position = "dodge") + # "dodge" positions bars side-by-side
  labs(title = "Proportion of tests meeting stop rule",
       x = "Round",
       y = "Proportion",
       fill = "Package") +
  theme_minimal() 

length_compare <- data.frame(
  mirtCAT = unlist(lapply(res_mirtCAT, function(x) x$test_length)),
  catR = unlist(lapply(res_catR, function(x) x$test_length)),
  theta = unlist(lapply(res_mirtCAT, function(x) x$theta_true))
) 
summary(length_compare)
length_df <- length_compare%>%
  mutate(theta_bin = cut(theta, breaks = 10, include.lowest = TRUE)) %>%
  group_by(theta_bin) %>%
  summarise(
    mean_mirtCAT = mean(mirtCAT, na.rm = TRUE),
    sd_mirtCAT   = sd(mirtCAT, na.rm = TRUE),
    mean_catR = mean(catR, na.rm = TRUE),
    sd_catR   = sd(catR, na.rm = TRUE),
    .groups = "drop"
  )
# Error bar plot comparing test length at 10 equally distanced theta bins
ggplot(length_df, aes(x = theta_bin)) +
  geom_point(aes(y = mean_mirtCAT, color = "mirtCAT")) +
  geom_errorbar(aes(ymin = mean_mirtCAT - sd_mirtCAT, ymax = mean_mirtCAT + sd_mirtCAT, color = "mirtCAT"), width = 0.2) +
  geom_point(aes(y = mean_catR, color = "catR")) +
  geom_errorbar(aes(ymin = mean_catR - sd_catR, ymax = mean_catR + sd_catR, color = "catR"), width = 0.2) +
  labs(title = "Test length across true ability levels",
       x = "Theta bins", y = "Mean test length ± SD", color = "Variable") +
  theme_minimal()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 120))

bias_compare <- data.frame(
  mirtCAT = unlist(lapply(res_mirtCAT, function(x) x$theta_est - x$theta_true)),
  catR = unlist(lapply(res_catR, function(x) x$estimatedThetas - x$thetas)),
  theta = unlist(lapply(res_mirtCAT, function(x) x$theta_true))
)
bias_df <- bias_compare %>%
  mutate(theta_bin = cut(theta, breaks = 10, include.lowest = TRUE)) %>%
  group_by(theta_bin) %>%
  summarise(
    mean_mirtCAT = mean(mirtCAT, na.rm = TRUE),
    mean_catR = mean(catR, na.rm = TRUE),
    .groups = "drop"
  )
# Scatter plot comparing conditional bias within theta bins
ggplot(bias_df, aes(x = theta_bin)) +
  geom_point(aes(y = mean_mirtCAT, color = "mirtCAT")) +
  geom_point(aes(y = mean_catR, color = "catR")) +
  labs(title = "Conditional bias across true ability levels",
       x = "Theta bins", y = "Conditional bias (estimated - true)", color = "Package") +
  theme_minimal()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

RMSE_df <- bias_compare %>%
  mutate_at(.vars = vars(mirtCAT, catR),
            .funs = ~.^2) %>% 
  mutate(theta_bin = cut(theta, breaks = 10, include.lowest = TRUE)) %>%
  group_by(theta_bin) %>%
  summarise(
    RMSE_mirtCAT = sqrt(mean(mirtCAT, na.rm = TRUE)),
    RMSE_catR = sqrt(mean(catR, na.rm = TRUE)),
    .groups = "drop"
  )
# Scatter plot comparing conditional RMSE within theta bins
ggplot(RMSE_df, aes(x = theta_bin)) +
  geom_point(aes(y = RMSE_mirtCAT, color = "mirtCAT")) +
  geom_point(aes(y = RMSE_catR, color = "catR")) +
  labs(title = "Conditional RMSE across true ability levels",
       x = "Theta bins", y = "Conditional RMSE", color = "Variable") +
  theme_minimal()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 0.45))

time_compare <- data.frame(
  mirtCAT = sapply(res_mirtCAT, function(x) x$time),
  catR = sapply(res_catR, function(x) x$finish.time - x$start.time),
  Round = seq(1:rounds)
) 
summary(time_compare)
time_df <- time_compare %>% 
  pivot_longer(cols = c("mirtCAT", "catR"),
               names_to = ("Package"),
               values_to = "Prop")
# Bar chart comparing runtime
ggplot(time_df, aes(x = Round, y = Prop, fill = Package)) +
  geom_col(position = "dodge") + # "dodge" positions bars side-by-side
  labs(title = "Time used per round",
       x = "Round",
       y = "Time(secs)",
       fill = "Package") +
  theme_minimal() +
  scale_x_continuous(breaks = unique(time_compare$Round))

exposure_mirtCAT <- data.frame(sapply(res_mirtCAT, function(x) x$exposure_rates))
exposure_mirtCAT$mean <- rowMeans(exposure_mirtCAT[, 1:rounds])   
exposure_mirtCAT$sd   <- apply(exposure_mirtCAT[, 1:rounds], 1, sd)
exposure_mirtCAT$Package <- "mirtCAT"

exposure_catR <- data.frame(sapply(res_catR, function(x) x$exposureRates))
exposure_catR$mean <- rowMeans(exposure_catR[, 1:rounds])   
exposure_catR$sd   <- apply(exposure_catR[, 1:rounds], 1, sd)
exposure_catR$Package <- "catR"

exposure_df <- rbind(exposure_mirtCAT, exposure_catR)
# Histogram comparing item exposure
ggplot(exposure_df, aes(x = mean, fill = Package)) +
  geom_histogram(position = "dodge", bins = 10) +
  labs(x = "Exposure", y = "Average Count", title = "Distribution of item exposure") +
  theme_minimal()

thetas_df <- data.frame(
  mirtCAT = unlist(lapply(res_mirtCAT, function(x) x$theta_est)),
  catR = unlist(lapply(res_catR, function(x) x$estimatedThetas)),
  theta = unlist(lapply(res_mirtCAT, function(x) x$theta_true))
) %>%
  pivot_longer(cols = c(mirtCAT, catR),
               names_to = "Package",
               values_to = "value")
# Scatter plot with regression line of estimated theta against true theta
ggplot(thetas_df, aes(x = theta, y = value, color = Package)) +
  geom_point(size = 1) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(title = "Estimated theta vs True theta",
       x = "True theta", y = "Estimated theta") +
  theme_minimal()


# # Set up item bank for catR
# item_bank <- genDichoMatrix(N_items, model = "2PL")
# # Set up true ability 
# thetas <- rnorm(N_persons)
# # Simulate responses
# responses <- genPattern(th = thetas, it = item_bank)
# 
# itemnames <- paste0('Item_', 1:N_items)
# colnames(responses) <- itemnames
# 
# # set up item bank for mirtCAT
# d = -item_bank$a * item_bank$b
# item_bank_mirt <- data.frame(a1 = item_bank$a, d)
# mod <- generate.mirt_object(item_bank_mirt, itemtype='2PL')
# #coef(mod, simplify = TRUE)
# 
# # Simulate using mirtCAT ________________________________
# 
# design <- list(
#   min_SEM = stop_SE  # minimum standard error or measurement to be reached for the latent traits (thetas) before the test is stopped
# )
# 
# start_mirtCAT <- Sys.time()
# res_mirtCAT <- mirtCAT(
#   mo = mod,
#   local_pattern = responses,
#   #preCAT = list(min_items = 1, max_items = 2, method = "EAP"), # use a random item to get initial ability estimate
#   start_item = sample(1:N_items, N_persons, replace = TRUE),
#   criteria = "MI",  
#   method = "EAP",     
#   design = design
# )
# end_mirtCAT <- Sys.time()
# # person results
# results_mirtCAT <- data.frame(
#   theta_true = thetas,
#   theta_est = sapply(res_mirtCAT, function(x) x$thetas),
#   SE = sapply(res_mirtCAT, function(x) x$SE_thetas),
#   items_answered = sapply(res_mirtCAT, function(x) length(x$items_answered))
# ) %>% 
#   mutate(terminate_successfully = ifelse(items_answered < N_items & SE < stop_SE, 1, 0))
# # exposure rate
# administered <- matrix(FALSE, nrow = N_persons, ncol = N_items)
# colnames(administered) <- paste0("Item_", 1:N_items)
# for (i in 1:N_persons) {
#   administered[i, res_mirtCAT[[i]]$items_answered] <- TRUE
# }
# item_counts <- colSums(administered)
# exposure_rates <- item_counts / N_persons
# 
# print(paste("Proportion of tests terminiated satisfying the stop criteria:", mean(results_mirtCAT$terminate_successfully)))
# print(paste("Time used:", end_mirtCAT - start_mirtCAT))
# print(paste("Bias:", mean(results_mirtCAT$theta_est - results_mirtCAT$theta_true)))
# print(paste("RMSE:", mean((results_mirtCAT$theta_est - results_mirtCAT$theta_true)^2)))
# print(paste("Mean test length:", mean(results_mirtCAT$items_answered)))
# print(paste("Max item exposure rate:", max(exposure_rates)))
# print(paste("Min item exposure rate:", min(exposure_rates)))

for (round in 1:10){
  set.seed(round)
  # Set up item bank for catR
  item_bank <- genDichoMatrix(N_items, model = "2PL")
  # Set up true ability 
  thetas <- rnorm(N_persons)
  # Simulate responses
  responses <- genPattern(th = thetas, it = item_bank)
  
  # itemnames <- paste0('Item_', 1:N_items)
  # colnames(responses) <- itemnames
  # 
  # # set up item bank for mirtCAT
  # d = -item_bank$a * item_bank$b
  # item_bank_mirt <- data.frame(a1 = item_bank$a, d)
  # mod <- generate.mirt_object(item_bank_mirt, itemtype='2PL')
  # #coef(mod, simplify = TRUE)
  
  # # Creation of 'test' list: expected a posteriori estimation and
  # # maximum Fisher information method
  # test <- list(method = "EAP", itemSelect = "MFI")
  # # Creation of a stopping rule: precision criterion, standard
  # # error to be reached 0.3
  # stop <- list(rule = "precision", thr = stop_SE)
  # # Creation of 'final' list: ML estimation of final ability
  # final <- list(method = "EAP")
  # # Default CAT generations, output not saved
  # res_catR[[round]] <- simulateRespondents(thetas = thetas,
  #                                 itemBank = item_bank, 
  #                                 responsesMatrix = responses,
  #                                 #start = list(nrItems = 1, seed = 1), # start with randomly selected 5 items
  #                                 start = list(theta = 0, randomesque = N_items), # Randomly choose the first item to start
  #                                 test = test, 
  #                                 stop = stop,
  #                                 final = final)
}

# Simulate using catR _____________________________________

# Creation of 'test' list: expected a posteriori estimation and
# maximum Fisher information method
# test <- list(method = "EAP", itemSelect = "MFI")
# # Creation of a stopping rule: precision criterion, standard
# # error to be reached 0.3
# stop <- list(rule = "precision", thr = stop_SE)
# # Creation of 'final' list: ML estimation of final ability
# final <- list(method = "EAP")
# # Default CAT generations, output not saved
# res_catR <- simulateRespondents(thetas = thetas,
#                                 itemBank = item_bank, 
#                                 responsesMatrix = responses,
#                                 #start = list(nrItems = 1, seed = 1), # start with randomly selected 5 items
#                                 start = list(theta = 0, randomesque = N_items), # Randomly choose the first item to start
#                                 test = test, 
#                                 stop = stop,
#                                 final = final)
# 
# print(paste("Proportion of tests terminiated satisfying the stop criteria:", sum(res_catR$thrOK)/length(res_catR$thrOK)))
# print(paste("Time used:", res_catR$finish.time - res_catR$start.time))
# print(paste("Bias:", res_catR$bias))
# print(paste("RMSE:", res_catR$RMSE))
# print(paste("Mean test length:", res_catR$testLength))
# print(paste("Max item exposure rate:", max(res_catR$exposureRates)))
# print(paste("Min item exposure rate:", min(res_catR$exposureRates)))
# # Items administered to respondent
# item_cols <- grep("items.administrated", names(res_catR$responses.df))
# items_all <- res_catR$responses.df[, item_cols]