library(caret)
library(pROC)
library(dplyr)
library(ranger)

#### ==== INPUT / OUTPUT PATHS (EDIT THESE) ====
flux_path    <- "F:/PostDoc_UMich/Cell_Death_Proj/Anova_input.txt"
flux_rf_out  <- "F:/PostDoc_UMich/Cell_Death_Proj/Flux_RF_results_tuned_hudai.txt"

#### ==== READ FLUX DATA ====
flux_raw <- read.table(flux_path, header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE, check.names = FALSE)

# Expect: Obj, ReactionID, Pathway, then 52 condition columns
stopifnot(ncol(flux_raw) >= 55)

Obj        <- flux_raw[[1]]
ReactionID <- flux_raw[[2]]
Pathway    <- flux_raw[[3]]

FeatureID <- paste0(Obj, "__", ReactionID)
FeatureID <- make.unique(as.character(FeatureID))

flux_mat <- as.matrix(flux_raw[, 4:ncol(flux_raw)])
rownames(flux_mat) <- FeatureID
stopifnot(ncol(flux_mat) == 52)

#### ==== BUILD GROUP LABELS BASED ON COLUMN ORDER ====
group_labels <- c(
  rep("Cell Death",    13),
  rep("Quiescence",    11),
  rep("Proliferation", 13),
  rep("Senescence",    15)
)
stopifnot(length(group_labels) == ncol(flux_mat))
groups <- unique(group_labels)

#### ==== TRANSPOSE: rows = samples, columns = features ====
X_flux <- as.data.frame(t(flux_mat))   # 52 x (#features)
X_flux$Group <- factor(group_labels)

#### ==== Helper: F1 and MCC (binary) ====
compute_f1_mcc <- function(obs, pred, positive = "Target") {
  obs  <- factor(obs,  levels = c("Other", "Target"))
  pred <- factor(pred, levels = c("Other", "Target"))
  
  TP <- sum(obs == positive & pred == positive)
  TN <- sum(obs != positive & pred != positive)
  FP <- sum(obs != positive & pred == positive)
  FN <- sum(obs == positive & pred != positive)
  
  precision <- ifelse((TP + FP) == 0, NA, TP / (TP + FP))
  recall    <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
  
  F1 <- ifelse(is.na(precision) || is.na(recall) || (precision + recall) == 0,
               NA,
               2 * precision * recall / (precision + recall))
  
  denom <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  MCC <- ifelse(denom == 0, NA, ((TP * TN) - (FP * FN)) / denom)
  
  list(F1 = F1, MCC = MCC)
}

#### ==== Helper: metrics for a given probability threshold ====
metrics_at_threshold <- function(obs, prob_target, thr) {
  pred_thr <- ifelse(prob_target >= thr, "Target", "Other")
  pred_thr <- factor(pred_thr, levels = c("Other","Target"))
  compute_f1_mcc(obs, pred_thr, positive = "Target")
}

#### ==== Threshold optimization per resample (conservative) ====
# Pre-specified rule: choose threshold that maximizes MCC within each CV resample.
# (You can switch to "F1" if your professor prefers; MCC is stricter/balanced.)
optimize_threshold_by_resample <- function(pred_df, grid = seq(0.05, 0.95, by = 0.01)) {
  # pred_df must contain: obs, Target(prob), Resample
  stopifnot(all(c("obs","Target","Resample") %in% colnames(pred_df)))
  
  thrs <- c()
  
  for (r in unique(pred_df$Resample)) {
    df_r <- pred_df[pred_df$Resample == r, , drop = FALSE]
    # skip tiny resamples (rare)
    if (nrow(df_r) < 5) next
    
    best_thr <- NA_real_
    best_mcc <- -Inf
    best_f1  <- -Inf
    
    for (t in grid) {
      m <- metrics_at_threshold(df_r$obs, df_r$Target, t)
      mcc <- ifelse(is.na(m$MCC), -Inf, m$MCC)
      f1  <- ifelse(is.na(m$F1),  -Inf, m$F1)
      
      # Primary: MCC, Secondary: F1
      if (mcc > best_mcc || (mcc == best_mcc && f1 > best_f1)) {
        best_mcc <- mcc
        best_f1  <- f1
        best_thr <- t
      }
    }
    if (!is.na(best_thr)) thrs <- c(thrs, best_thr)
  }
  
  if (length(thrs) == 0) return(NA_real_)
  median(thrs)  # median is robust/stable
}

#### ==== trainControl: Monte-Carlo 80/20 CV, save predictions ====
ctrl_flux <- trainControl(
  method          = "LGOCV",
  p               = 0.8,
  number          = 10,
  classProbs      = TRUE,
  savePredictions = "final"
)

#### ==== RF hyperparameters to try ====
ntree_grid <- c(500, 1000, 2000)

p <- ncol(X_flux) - 1
mtry_grid <- unique(pmax(1, round(c(sqrt(p), p/20, p/10, p/5))))

tune_grid <- expand.grid(
  mtry          = mtry_grid,
  splitrule     = c("gini"),
  min.node.size = c(1, 5, 10)
)

flux_rf_results <- data.frame()

#### ==== LOOP: One-vs-Rest Classification For Each Group ====
for (g in groups) {
  cat("\n=== Group:", g, "vs Rest (RF tuned + threshold opt) ===\n")
  
  y <- ifelse(X_flux$Group == g, "Target", "Other")
  y <- factor(y, levels = c("Other","Target"))
  
  data_ml <- X_flux
  data_ml$Class <- y
  data_ml$Group <- NULL
  
  best_model <- NULL
  best_acc   <- -Inf
  best_ntree <- NA_integer_
  
  for (nt in ntree_grid) {
    cat("  -> Trying ntree =", nt, "\n")
    
    set.seed(123)
    fit_try <- train(
      Class ~ .,
      data       = data_ml,
      method     = "ranger",
      metric     = "Accuracy",
      trControl  = ctrl_flux,
      tuneGrid   = tune_grid,
      num.trees  = nt,
      importance = "impurity"
    )
    
    best_row <- fit_try$results[which.max(fit_try$results$Accuracy), ]
    acc_try  <- best_row$Accuracy
    
    if (acc_try > best_acc) {
      best_acc   <- acc_try
      best_model <- fit_try
      best_ntree <- nt
    }
  }
  
  # Default metrics from caret predictions (uses highest prob class; in binary often ~0.5-like)
  auc_rf <- NA_real_
  F1_def <- NA_real_
  MCC_def <- NA_real_
  
  # Optimized-threshold metrics
  thr_opt <- NA_real_
  F1_opt <- NA_real_
  MCC_opt <- NA_real_
  
  if (!is.null(best_model$pred) && nrow(best_model$pred) > 0) {
    pred_df <- best_model$pred
    
    # Ensure levels are consistent
    pred_df$obs  <- factor(pred_df$obs,  levels = c("Other","Target"))
    pred_df$pred <- factor(pred_df$pred, levels = c("Other","Target"))
    
    # AUC from Target prob
    if ("Target" %in% colnames(pred_df)) {
      roc_try <- try(
        roc(response = pred_df$obs,
            predictor = pred_df$Target,
            levels = c("Other","Target"),
            direction = "<"),
        silent = TRUE
      )
      if (!inherits(roc_try, "try-error")) {
        auc_rf <- as.numeric(auc(roc_try))
      }
    }
    
    # Default F1/MCC from caret's predicted class
    m_def <- compute_f1_mcc(pred_df$obs, pred_df$pred, positive = "Target")
    F1_def  <- m_def$F1
    MCC_def <- m_def$MCC
    
    # Threshold optimization (pre-specified: maximize MCC within each resample)
    thr_opt <- optimize_threshold_by_resample(pred_df, grid = seq(0.05, 0.95, by = 0.01))
    
    if (!is.na(thr_opt)) {
      m_opt <- metrics_at_threshold(pred_df$obs, pred_df$Target, thr_opt)
      F1_opt  <- m_opt$F1
      MCC_opt <- m_opt$MCC
    }
  }
  
  bp <- best_model$bestTune
  
  flux_rf_results <- rbind(
    flux_rf_results,
    data.frame(
      Group          = g,
      Model          = "RandomForest(ranger)",
      Best_ntree     = best_ntree,
      Best_mtry      = bp$mtry,
      Best_nodeSize  = bp$min.node.size,
      AUC            = auc_rf,
      Accuracy       = best_acc,
      F1_default     = F1_def,
      MCC_default    = MCC_def,
      Threshold_opt  = thr_opt,
      F1_opt         = F1_opt,
      MCC_opt        = MCC_opt,
      stringsAsFactors = FALSE
    )
  )
}

#### ==== SAVE RESULTS ====
write.table(flux_rf_results, flux_rf_out,
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nTuned RF + threshold-opt results saved to:\n", flux_rf_out, "\n")
print(flux_rf_results)

###############################################################
################ LOAD NEW SENNET TEST DATA ####################
###############################################################

###############################################################
################ LOAD NEW SENNET TEST DATA ####################
###############################################################
###############################################################
################ LOAD NEW SENNET TEST DATA ####################
###############################################################

sennet_path <- "F:/PostDoc_UMich/Cell_Death_Proj/Bulk_Analysis_V3/SenNet/Mouse/SenNet_input.txt"

sennet_raw <- read.table(
  sennet_path,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

###############################################################
############ CREATE SAME FEATURE IDS AS TRAIN #################
###############################################################

Obj2        <- sennet_raw[[1]]
ReactionID2 <- sennet_raw[[2]]

FeatureID2 <- paste0(Obj2, "__", ReactionID2)
FeatureID2 <- make.unique(as.character(FeatureID2))

sennet_mat <- as.matrix(sennet_raw[, 4:ncol(sennet_raw)])

rownames(sennet_mat) <- FeatureID2


###############################################################
############ TRANSPOSE AND ASSIGN SAMPLE NAMES ################
###############################################################

X_test <- as.data.frame(
  t(sennet_mat),
  check.names = FALSE
)

# ***** THIS LINE FIXES YOUR PROBLEM *****
rownames(X_test) <- colnames(sennet_raw)[4:ncol(sennet_raw)]

# verify
cat("\nExample SenNet sample names:\n")
print(head(rownames(X_test)))


###############################################################
############ ALIGN FEATURES WITH TRAINING DATA ################
###############################################################

train_feats <- colnames(X_flux)[colnames(X_flux) != "Group"]

# enforce identical order
X_test <- X_test[, train_feats, drop = FALSE]


###############################################################
################ FORCE NUMERIC ################################
###############################################################

X_test[] <- lapply(X_test, as.numeric)


###############################################################
################ SCALE USING TRAINING PARAMETERS ##############
###############################################################

train_mean <- apply(
  X_flux[, train_feats],
  2,
  mean
)

train_sd <- apply(
  X_flux[, train_feats],
  2,
  sd
)

train_sd[train_sd == 0] <- 1

X_test <- as.data.frame(
  scale(
    X_test,
    center = train_mean,
    scale = train_sd
  )
)

colnames(X_test) <- train_feats
rownames(X_test) <- colnames(sennet_raw)[4:ncol(sennet_raw)]


###############################################################
######## TRAIN FINAL SENESCENCE VS REST MODEL #################
###############################################################

g <- "Senescence"

y <- ifelse(
  X_flux$Group == g,
  "Target",
  "Other"
)

y <- factor(
  y,
  levels = c("Other", "Target")
)

data_ml <- X_flux

data_ml$Class <- y

data_ml$Group <- NULL


final_model <- train(
  
  Class ~ .,
  
  data = data_ml,
  
  method = "ranger",
  
  num.trees =
    flux_rf_results$Best_ntree[
      flux_rf_results$Group == "Senescence"
    ],
  
  tuneGrid = expand.grid(
    
    mtry =
      flux_rf_results$Best_mtry[
        flux_rf_results$Group == "Senescence"
      ],
    
    splitrule = "gini",
    
    min.node.size =
      flux_rf_results$Best_nodeSize[
        flux_rf_results$Group == "Senescence"
      ]
    
  ),
  
  trControl =
    trainControl(
      method = "none",
      classProbs = TRUE
    )
)


###############################################################
################ PREDICT SENNET ###############################
###############################################################

pred_prob <- predict(
  final_model,
  newdata = X_test,
  type = "prob"
)


###############################################################
################ APPLY THRESHOLDS #############################
###############################################################

thr_opt <-
  flux_rf_results$Threshold_opt[
    flux_rf_results$Group == "Senescence"
  ]

pred_opt <- ifelse(
  pred_prob$Target >= thr_opt,
  "Senescence",
  "Not_Senescence"
)

pred_05 <- ifelse(
  pred_prob$Target >= 0.5,
  "Senescence",
  "Not_Senescence"
)


###############################################################
################ SAVE RESULTS #################################
###############################################################

output <- data.frame(
  
  Sample =
    rownames(X_test),
  
  Senescence_Probability =
    pred_prob$Target,
  
  Pred_thrOpt =
    pred_opt,
  
  Pred_0p5 =
    pred_05,
  
  stringsAsFactors = FALSE
)


write.table(
  
  output,
  
  "F:/PostDoc_UMich/Cell_Death_Proj/Bulk_Analysis_V3/SenNet_SC_prediction.txt",
  
  sep = "\t",
  
  row.names = FALSE,
  
  quote = FALSE
  
)


cat("\nPrediction saved successfully\n")

cat("\nPreview of output:\n")

print(head(output))
flux_rf_results$Threshold_opt[flux_rf_results$Group == "Senescence"]