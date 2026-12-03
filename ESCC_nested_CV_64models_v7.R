###############################################################################
# ESCC machine-learning reanalysis v7: 64 pipelines + full gene workbook + two transparent rankings
# Purpose:
# 1) nested CV on TCGA development data only, with patient-grouped folds;
# 2) select the final pipeline using TCGA only (never use GEO AUC to rank models);
# 3) evaluate the locked model separately in GSE161533/GSE23400/GSE20347;
# 4) assess Enet(alpha=0.2) feature-selection stability by patient-level bootstrap.
# NOTE: historical reported Enet genes = 55, not 56; never force LAMB1
#       into any classifier or force a particular model to rank first.
#
# IMPORTANT:
# - The latest methods.xlsx has 64 unique pipelines (Model column only).
#   Its legacy CRC performance columns are intentionally ignored.
# - The uploaded expression matrices contain 117 common genes, not 126.
# - This script uses the ML.R functions supplied with the project.
# - This script is a reanalysis template; run it in your own R environment,
#   inspect all warnings/errors, and report only successfully completed results.
###############################################################################

## 0. User settings (V7: 64 models + original four-cohort heatmap + gene workbook) -----------------------------------------------------------
## Change to TRUE only for a quick installation/debugging test. Not reportable.
SMOKE_TEST <- FALSE # use TRUE for a quick 2-3-model test; rerun FALSE for all 64
RUN_ALL_MODEL_GEO_HEATMAP <- TRUE # descriptive only; NEVER used to select models
project_dir <- "C:/Users/MI/Desktop/wd_analysis/5.机器学习/PredictiveML_test/test/2/ESCC_reanalysis_64models_v5_RFfix/ESCC_64models_v7_glmBoost_fix"; 
setwd(project_dir)
project_dir <- getwd()  # unzip the bundle, open RStudio in this directory
input_dir   <- file.path(project_dir, "InputData")
code_dir    <- file.path(project_dir, "Codes")
result_dir  <- file.path(project_dir, "Results_reanalysis_v7_formal")
if (dir.exists(result_dir) &&
    length(list.files(result_dir, all.files=FALSE)) > 0L) {
  stop("Results_reanalysis_v7_formal already contains files. Rename or archive it before a clean rerun; caches will NOT be silently reused.")
}
dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)

EXPECTED_METHOD_COUNT <- 64L
OUTER_K <- 3L
INNER_K <- 3L
OUTER_REPEATS <- if (SMOKE_TEST) 1L else 5L
BOOTSTRAP_B <- if (SMOKE_TEST) 20L else 500L
MIN_SELECTED_FEATURES <- 1L # at least one usable gene; RF may legitimately select 1-5 genes
POSITIVE_CLASS <- "1"     # outcome 1 = ESCC; outcome 0 = normal
set.seed(20261112)
error_log_file <- file.path(result_dir, "run_errors.log")
cat("ESCC v7 reanalysis started: ", as.character(Sys.time()), "\n", file = error_log_file)
feature_log_file <- file.path(result_dir, "feature_selection_counts.tsv")
writeLines("timestamp\tmethod\tselector\tlearner\tn_features\tseed",
           con = feature_log_file)
record_error <- function(context, e) {
  msg <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ",
                context, " : ", conditionMessage(e), "\n")
  cat(msg, file = error_log_file, append = TRUE)
  message(msg)
  invisible(NULL)
}

## Stop BEFORE time-consuming model training if required plotting/export
## capabilities are missing. Please install them first.
if (!requireNamespace("openxlsx",quietly=TRUE))
  stop("Please install.packages('openxlsx') to export model genes to Excel.")
if (RUN_ALL_MODEL_GEO_HEATMAP && !requireNamespace("ComplexHeatmap",quietly=TRUE))
  stop("Install ComplexHeatmap before formal run: BiocManager::install('ComplexHeatmap')")
if (RUN_ALL_MODEL_GEO_HEATMAP && !requireNamespace("circlize",quietly=TRUE))
  stop("Please install.packages('circlize') for the original-style AUC heatmap")

## 1. Packages and original ML functions -------------------------------------
required_pkgs <- c("openxlsx", "glmnet", "caret", "pROC", "randomForestSRC",
                   "plsRglm", "gbm", "mboost", "e1071", "MASS", "xgboost")
invisible(lapply(required_pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("Missing R package: ", p, ". Please install it before running.")
  }
}))
## ML.R calls e.g. svm(), rfsrc(), gbm(), glmboost(), naiveBayes(), etc.
## without namespace qualification. Every supplying package MUST be attached.
suppressPackageStartupMessages({
  for (pkg in required_pkgs) library(pkg, character.only = TRUE)
})
source(file.path(code_dir, "ML.R"))

## Stepglm correction: forward selection must start from intercept-only model.
## The original ML.R starts from a full model even for direction="forward".
## This changes the fitted algorithm, so all nested-CV results must be rerun.
RunStepglm <- function(Train_set, Train_label, mode, classVar, direction) {
  dat <- as.data.frame(Train_set)
  dat[[classVar]] <- as.numeric(as.character(Train_label[[classVar]]))
  if (!all(dat[[classVar]] %in% c(0, 1))) {
    stop("RunStepglm: outcome must be 0/1.")
  }
  if (!direction %in% c("forward", "backward", "both")) {
    stop("RunStepglm: unknown selection direction ", direction)
  }
  full_formula <- stats::reformulate(colnames(Train_set), response = classVar)
  null_formula <- stats::reformulate("1", response = classVar)
  start_formula <- if (direction == "forward") null_formula else full_formula
  start_fit <- stats::glm(start_formula, family = stats::binomial(), data = dat)
  fit <- stats::step(start_fit,
                     scope = list(lower = null_formula, upper = full_formula),
                     direction = direction, trace = 0)
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(setdiff(names(stats::coef(fit)), "(Intercept)"))
  stop("RunStepglm: unknown mode ", mode)
}


## 2. Patch Elastic Net CV to use patient-grouped fold IDs -------------------
## RunEnet in the supplied ML.R uses random 10-fold CV and does not accept
## patient groups. The option ML.group_foldid is set by fit_pipeline() below.
## Keep lambda selection by binomial deviance, as in the original cv.glmnet
## default; the outer/inner model comparison is evaluated by AUC.
RunEnet <- function(Train_set, Train_label, mode, classVar, alpha) {
  x <- as.matrix(Train_set)
  y <- as.numeric(as.character(Train_label[[classVar]]))
  if (length(unique(y)) != 2L) stop("Elastic Net training partition has one class.")

  foldid <- getOption("ML.group_foldid", NULL)
  if (is.null(foldid) || length(foldid) != length(y) || anyNA(foldid) ||
      length(unique(foldid)) < 3L) {
    k <- min(5L, min(table(factor(y, levels = c(0, 1)))))
    if (k < 3L) stop("Too few samples in the minority class for cv.glmnet.")
    foldid <- caret::createFolds(factor(y, levels = c(0, 1)),
                                 k = k, list = FALSE)
  }

  cv.fit <- glmnet::cv.glmnet(
    x = x, y = y, family = "binomial", alpha = alpha,
    foldid = as.integer(foldid), type.measure = "deviance",
    standardize = FALSE
  )
  fit <- glmnet::glmnet(
    x = x, y = y, family = "binomial", alpha = alpha,
    lambda = cv.fit$lambda.min, standardize = FALSE
  )
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
  stop("Unknown RunEnet mode: ", mode)
}

## 2b. Patch XGBoost training so tuning uses grouped patient folds ---------
## The original ML.R used sample-wise folds (createFolds) and legacy
## watchlist/evaluation-log arguments; the new routine uses xgb.cv with
## fold indices constructed from patient groups in the training partition.
RunXGBoost <- function(Train_set, Train_label, mode, classVar) {
  X <- as.matrix(Train_set)
  y <- as.numeric(as.character(Train_label[[classVar]]))
  foldid <- getOption("ML.group_foldid", NULL)
  if (is.null(foldid) || length(foldid) != nrow(X)) {
    stop("Grouped XGBoost tuning requires ML.group_foldid to be present.")
  }
  dmat <- xgboost::xgb.DMatrix(data = X, label = y)
  param <- list(objective = "binary:logistic", eval_metric = "logloss",
                max_depth = 2, eta = 0.1, nthread = 2)
  folds <- lapply(sort(unique(foldid)), function(f) which(foldid == f))
  cv <- xgboost::xgb.cv(params = param, data = dmat, nrounds = 120,
                        folds = folds, early_stopping_rounds = 12,
                        verbose = 0)
  best_nround <- cv$best_iteration
  if (is.null(best_nround) || !is.finite(best_nround)) {
    stop("XGBoost grouped CV did not return best_iteration.")
  }
  native_fit <- xgboost::xgb.train(params = param, data = dmat,
                                   nrounds = as.integer(best_nround), verbose = 0)
  ## Do not attach arbitrary fields to xgb.Booster: some newer xgboost
  ## releases implement the booster via a non-list external pointer.
  fit <- structure(list(model = native_fit, subFeature = colnames(Train_set)),
                   class = "escc_xgb")
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(colnames(Train_set))
  stop("Unknown RunXGBoost mode.")
}

## 3. Patch SVM score extraction: use P(ESCC), not predicted class labels -----
## In the supplied ML.R, CalPredictScore() returns predict.svm() class labels
## for SVM. AUC must be calculated from continuous class probabilities.
CalPredictScore <- function(fit, new_data, type = "lp") {
  new_data <- as.data.frame(new_data[, fit$subFeature, drop = FALSE])

  if (inherits(fit, "escc_xgb")) {
    return(as.numeric(predict(fit$model, as.matrix(new_data))))
  }

  if (inherits(fit, "svm.formula")) {
    pred_class <- predict(fit, new_data, probability = TRUE)
    prob <- attr(pred_class, "probabilities")
    if (is.null(prob)) stop("SVM probabilities were not returned.")
    if (!("1" %in% colnames(prob))) {
      stop("SVM probability matrix does not contain positive class '1'.")
    }
    return(as.numeric(prob[, "1"]))
  }

  RS <- switch(
    EXPR = class(fit)[1],
    "lognet"       = predict(fit, type = "response", newx = as.matrix(new_data)),
    "glm"          = predict(fit, type = "response", newdata = new_data),
    "train"        = {
      pr <- predict(fit, newdata, type = "prob")
      if (!("1" %in% colnames(pr))) stop("Missing positive class 1 in caret probabilities.")
      pr[, "1"]
    },
    "glmboost"     = predict(fit, type = "response", newdata = new_data),
    "plsRglmmodel" = predict(fit, type = "response", newdata = new_data),
    "rfsrc"        = predict(fit, new_data)$predicted[, "1"],
    "gbm"          = predict(fit, newdata = new_data, n.trees = fit$n.trees, type = "response"),
    "xgb.Booster"  = predict(fit, as.matrix(new_data)),
    "naiveBayes"   = predict(fit, newdata = new_data, type = "raw")[, "1"],
    stop("Unsupported model class in CalPredictScore: ", class(fit)[1])
  )
  result <- as.numeric(as.vector(RS))
  if (any(!is.finite(result))) stop("Nonfinite risk scores returned by model.")
  result
}

## 3b. Load corrected training-stage algorithms and score extraction ----------
## Overrides selected original ML.R functions; no GEO labels are consulted.
source(file.path(project_dir, "ESCC_ML_patches_v7.R"), local=FALSE)
source(file.path(project_dir, "ESCC_plot_v7.R"), local=FALSE)
source(file.path(project_dir, "ESCC_export_v7.R"), local=FALSE)

## 4. Read and audit the uploaded data ---------------------------------------
Train_expr0 <- read.table(file.path(input_dir, "Training_expr.txt"),
                          header = TRUE, sep = "\t", row.names = 1,
                          check.names = FALSE)
Train_class0 <- read.table(file.path(input_dir, "Training_class.txt"),
                           header = TRUE, sep = "\t", row.names = 1,
                           check.names = FALSE)
Test_expr0 <- read.table(file.path(input_dir, "Testing_expr.txt"),
                         header = TRUE, sep = "\t", row.names = 1,
                         check.names = FALSE)
Test_class0 <- read.table(file.path(input_dir, "Testing_class.txt"),
                          header = TRUE, sep = "\t", row.names = 1,
                          check.names = FALSE)

train_samples <- intersect(rownames(Train_class0), colnames(Train_expr0))
test_samples  <- intersect(rownames(Test_class0), colnames(Test_expr0))
common_genes  <- intersect(rownames(Train_expr0), rownames(Test_expr0))

if (length(common_genes) < 2L) stop("Too few common genes between train and test.")
Train_expr <- t(as.matrix(Train_expr0[common_genes, train_samples, drop = FALSE]))
Test_expr  <- t(as.matrix(Test_expr0[common_genes, test_samples, drop = FALSE]))

y_train <- as.numeric(as.character(Train_class0[train_samples, "outcome"]))
y_test  <- as.numeric(as.character(Test_class0[test_samples, "outcome"]))
cohort_test <- as.character(Test_class0[test_samples, "Cohort"])

if (!all(na.omit(unique(y_train)) %in% c(0, 1)) ||
    !all(na.omit(unique(y_test)) %in% c(0, 1))) {
  stop("Outcome must be coded 0=normal and 1=ESCC.")
}
if (anyNA(Train_expr) || anyNA(Test_expr)) {
  stop("Missing expression values detected; resolve them before modeling.")
}

## TCGA patient ID = first three barcode fields; keeps paired samples together.
patient_id <- vapply(strsplit(rownames(Train_expr), "\\."),
                     function(z) paste(z[seq_len(min(3L, length(z)))],
                                        collapse = "."),
                     character(1))

audit <- list(
  train_n = nrow(Train_expr),
  train_class = table(factor(y_train, levels = c(0, 1))),
  train_patient_n = length(unique(patient_id)),
  test_n = nrow(Test_expr),
  test_class_by_cohort = table(cohort_test, factor(y_test, levels = c(0, 1))),
  n_common_genes = length(common_genes),
  duplicated_patient_samples = sort(table(patient_id)[table(patient_id) > 1])
)
capture.output(str(audit), file = file.path(result_dir, "data_audit.txt"))
print(audit)
if (length(common_genes) != 117L) {
  warning("Expected 117 shared genes, found ", length(common_genes),
          ". Verify that the current InputData matrices are the final versions.")
}
expected_cohorts <- c("GSE161533", "GSE23400", "GSE20347")
if (!setequal(unique(cohort_test), expected_cohorts)) {
  stop("Unexpected GEO cohorts: ", paste(unique(cohort_test), collapse = ", "))
}
for (cc in expected_cohorts) {
  if (!setequal(unique(y_test[cohort_test == cc]), c(0, 1))) {
    stop("Test cohort ", cc, " lacks one class and has undefined ROC AUC.")
  }
}

## 5. Load the latest 64-pipeline list from Model column only ------------------
methods_file <- file.path(code_dir, "methods.xlsx")
methods_raw <- openxlsx::read.xlsx(methods_file, startRow = 2)
if (!("Model" %in% colnames(methods_raw))) {
  stop("methods.xlsx must contain a column named 'Model'.")
}
methods <- unique(gsub("-| ", "", as.character(methods_raw$Model)))
methods <- methods[!is.na(methods) & nzchar(methods)]

message("Number of unique pipelines in the uploaded methods.xlsx: ",
        length(methods))
if (length(methods) != EXPECTED_METHOD_COUNT) {
  stop(
    "The uploaded methods.xlsx contains ", length(methods),
    " unique pipelines, whereas EXPECTED_METHOD_COUNT is ",
    EXPECTED_METHOD_COUNT, ". Check that you copied the latest 64-model workbook ",
    "into Codes/methods.xlsx. Do not silently truncate or reorder the list."
  )
}

## For quick debug, restrict to two deterministic models while keeping original
## 64-model list untouched. Turn SMOKE_TEST=FALSE for publishable results.
if (SMOKE_TEST) {
  methods <- intersect(methods, c("Enet[alpha=0.2]", "Lasso", "Ridge"))
  if (length(methods) < 2L) stop("Smoke-test models missing from workbook.")
  message("SMOKE_TEST=TRUE: only ", length(methods), " methods; do not report these AUCs.")
}

## 6. Utilities: grouped folds and fold-specific scaling ----------------------
make_group_foldid <- function(y, group, k = 3L, seed = 1L,
                              max_attempts = 250L) {
  ## Each patient stays in a single fold. Grouped, approximately stratified.
  y <- as.character(y)
  group <- as.character(group)
  classes <- c("0", "1")
  if (!setequal(unique(y), classes)) stop("Grouped CV requires classes 0 and 1.")
  if (length(unique(group)) < k) stop("Fewer patient groups than folds.")
  tab <- table(group = group, outcome = factor(y, levels = classes))
  if (sum(tab[, "0"] > 0L) < k || sum(tab[, "1"] > 0L) < k) {
    stop("Too few class-bearing patient groups for grouped ", k, "-fold CV.")
  }
  total_target <- colSums(tab) / k

  for (attempt in seq_len(max_attempts)) {
    set.seed(seed + attempt - 1L)
    normal_groups <- sample(rownames(tab)[tab[, "0"] > 0],
                            size = sum(tab[, "0"] > 0))
    other_groups <- setdiff(rownames(tab), normal_groups)
    if (length(other_groups)) other_groups <- sample(other_groups)
    fold_groups <- vector("list", k)
    counts <- matrix(0, nrow = k, ncol = 2,
                     dimnames = list(NULL, classes))
    ## Guarantee a normal-bearing patient in each fold first.
    for (ff in seq_len(k)) {
      g <- normal_groups[ff]
      fold_groups[[ff]] <- g
      counts[ff, ] <- tab[g, ]
    }
    remaining <- c(normal_groups[-seq_len(k)], other_groups)
    for (g in remaining) {
      score <- vapply(seq_len(k), function(ff) {
        projected <- counts
        projected[ff, ] <- projected[ff, ] + tab[g, ]
        sum(sweep((sweep(projected, 2, total_target, "-"))^2,
                  2, pmax(total_target, 1), "/"))
      }, numeric(1))
      candidates <- which(abs(score - min(score)) <= 1e-9)
      ff <- candidates[sample.int(length(candidates), size = 1L)]
      fold_groups[[ff]] <- c(fold_groups[[ff]], g)
      counts[ff, ] <- counts[ff, ] + tab[g, ]
    }
    foldid <- integer(length(group))
    for (ff in seq_len(k)) foldid[group %in% fold_groups[[ff]]] <- ff
    if (all(vapply(seq_len(k), function(ff)
      setequal(unique(y[foldid == ff]), classes), logical(1)))) {
      stopifnot(all(vapply(split(foldid, group),
                           function(v) length(unique(v)) == 1L, logical(1))))
      return(foldid)
    }
  }
  stop("Unable to build grouped stratified folds containing both classes. ",
       "Consider reducing k and inspect TCGA patient/label counts.")
}

fit_scaler <- function(X) {
  X <- as.matrix(X)
  mu <- colMeans(X)
  sig <- apply(X, 2, sd)
  sig[!is.finite(sig) | sig == 0] <- 1
  list(center = mu, scale = sig, genes = colnames(X))
}

apply_scaler <- function(X, scaler) {
  X <- as.matrix(X[, scaler$genes, drop = FALSE])
  Z <- sweep(X, 2, scaler$center, "-")
  Z <- sweep(Z, 2, scaler$scale, "/")
  Z[!is.finite(Z)] <- 0
  Z
}

## External GEO cohorts are standardized separately, as in the original code.
## This is label-blind but transductive: it uses all expression samples in each
## GEO cohort. It supports cohort-level retrospective validation, not true
## single-sample deployment. A train-derived scaling sensitivity analysis is
## recommended if the platforms/units are sufficiently comparable.
scale_external_by_cohort <- function(X, cohort) {
  X <- as.matrix(X)
  out <- X
  for (cc in unique(cohort)) {
    ii <- which(cohort == cc)
    z <- scale(X[ii, , drop = FALSE], center = TRUE, scale = TRUE)
    z[!is.finite(z)] <- 0
    out[ii, ] <- z
  }
  out
}

safe_auc <- function(y, score) {
  y <- factor(as.character(y), levels = c("0", "1"))
  if (length(unique(y[!is.na(y)])) != 2L ||
      any(!is.finite(score))) return(NA_real_)
  r <- tryCatch(
    pROC::roc(response = y, predictor = as.numeric(score),
              levels = c("0", "1"), direction = "<", quiet = TRUE),
    error = function(e) NULL
  )
  if (is.null(r)) return(NA_real_)
  as.numeric(pROC::auc(r))
}

## 7. Fit/predict one pipeline (at least one selected feature required) ------------------------------------------------
fit_pipeline <- function(method, X, y, group, seed = 1L) {
  set.seed(seed)
  X <- as.data.frame(X)
  y <- as.numeric(as.character(y))
  group <- as.character(group)
  lab <- data.frame(outcome = y)
  scaler <- fit_scaler(X)
  Xz <- as.data.frame(apply_scaler(X, scaler))

  parts <- strsplit(gsub("-| ", "", method), "\\+")[[1]]
  if (length(parts) == 1L) {
    selector <- "simple"
    learner <- parts[1]
  } else {
    selector <- parts[1]
    learner <- parts[2]
  }

  old_foldid <- getOption("ML.group_foldid", NULL)
  on.exit(options(ML.group_foldid = old_foldid), add = TRUE)

  k_internal <- min(3L, min(table(factor(y, levels = c(0, 1)))))
  if (k_internal < 3L) stop("Too few minority-class samples for internal CV.")
  foldid <- make_group_foldid(y, group, k = k_internal, seed = seed)
  options(ML.group_foldid = foldid)

  if (selector == "simple") {
    vars <- colnames(Xz)
  } else {
    vars <- RunML(method = selector, Train_set = Xz,
                  Train_label = lab, mode = "Variable",
                  classVar = "outcome")
  }
  vars <- intersect(unique(as.character(vars)), colnames(Xz))
  ## Log every fold's preselection size, including short (<6-gene) signatures.
  cat(paste(format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), method,
            selector, learner, length(vars), seed, sep = "\t"), "\n",
      sep = "", file = feature_log_file, append = TRUE)
  if (length(vars) < MIN_SELECTED_FEATURES) {
    stop("Pipeline ", method, " retained ", length(vars),
         " features (requires at least ", MIN_SELECTED_FEATURES, ").")
  }

  fit <- RunML(method = learner,
               Train_set = Xz[, vars, drop = FALSE],
               Train_label = lab, mode = "Model",
               classVar = "outcome")
  # Distinguish variable selection from nonsparse models that USE all inputs.
  # Ridge, RF, SVM, LDA/PCA, GBM, XGBoost and NaiveBayes do not select a
  # sparse gene list by nonzero coefficients; list their model INPUT genes.
  full_input_learners <- c("Ridge","RF","SVM","LDA","GBM","XGBoost","NaiveBayes")
  if (grepl("^Enet\\[alpha=0(\\.0+)?\\]$", learner))
    full_input_learners <- c(full_input_learners, learner)
  selected <- if (learner %in% full_input_learners || inherits(fit,"escc_pca_lda") ||
                  inherits(fit,"escc_xgb")) {
    vars
  } else if (inherits(fit,"glm")) {
    setdiff(names(stats::coef(fit))[is.finite(stats::coef(fit))], "(Intercept)")
  } else {
    tryCatch(ExtractVar(fit), error = function(e) {
      record_error(paste0("ExtractVar method=", method), e)
      character(0)
    })
  }
  selected <- intersect(unique(as.character(selected)), vars)


  list(method = method, fit = fit, scaler = scaler,
       preselected = vars, selected = selected)
}

predict_pipeline <- function(object, Xnew, already_scaled = FALSE) {
  Xnew <- as.data.frame(Xnew)
  if (!already_scaled) {
    Xnew <- as.data.frame(apply_scaler(Xnew, object$scaler))
  } else {
    Xnew <- Xnew[, object$scaler$genes, drop = FALSE]
  }
  as.numeric(CalPredictScore(object$fit, new_data = Xnew))
}

## 8. Inner-loop model selection: all candidate pipelines are compared using
##    inner out-of-fold predictions from the development data only.
select_pipeline_inner <- function(X, y, group, methods,
                                  inner_k = 3L, seed = 1L) {
  inner_foldid <- make_group_foldid(y, group, k = inner_k, seed = seed)
  method_auc <- setNames(rep(NA_real_, length(methods)), methods)
  method_pred <- vector("list", length(methods))
  names(method_pred) <- methods

  for (m in methods) {
    message("  Inner evaluation: ", m)
    oof <- rep(NA_real_, length(y))
    ok <- TRUE

    for (ff in seq_len(inner_k)) {
      idx_val <- which(inner_foldid == ff)
      idx_tr  <- which(inner_foldid != ff)

      fit <- tryCatch(
        fit_pipeline(m, X[idx_tr, , drop = FALSE], y[idx_tr],
                     group[idx_tr], seed = seed + ff),
        error = function(e) {
          record_error(paste0("inner fit method=", m, " fold=", ff), e)
          NULL
        }
      )
      if (is.null(fit)) {
        ok <- FALSE
        break
      }
      pred <- tryCatch(
        predict_pipeline(fit, X[idx_val, , drop = FALSE]),
        error = function(e) {
          record_error(paste0("inner predict method=", m, " fold=", ff), e)
          NULL
        }
      )
      if (is.null(pred) || length(pred) != length(idx_val) ||
          any(!is.finite(pred))) {
        ok <- FALSE
        break
      }
      oof[idx_val] <- pred
    }

    if (ok && all(is.finite(oof))) {
      method_auc[m] <- safe_auc(y, oof)
      method_pred[[m]] <- oof
    } else {
      cat("Pipeline failed in inner CV: ", m, "\n", file = error_log_file,
          append = TRUE)
    }
  }

  if (all(is.na(method_auc))) {
    stop("All candidate pipelines failed in inner CV. Inspect ML.R errors.")
  }
  best <- names(which.max(method_auc))
  list(best = best, auc = method_auc,
       best_oof = method_pred[[best]],
       predictions = method_pred)
}

## 9. Nested CV: the outer test fold is never used to select a method ----------
nested_cv <- function(X, y, group, methods,
                      outer_k = 3L, inner_k = 3L,
                      repeats = 5L, seed = 2026L) {
  pred_mat <- matrix(NA_real_, nrow = nrow(X), ncol = repeats)
  colnames(pred_mat) <- paste0("Repeat", seq_len(repeats))
  selected <- character(0)
  fold_log <- list()
  log_i <- 1L

  for (rr in seq_len(repeats)) {
    message("\nOUTER REPEAT ", rr, "/", repeats)
    outer_foldid <- make_group_foldid(y, group, k = outer_k,
                                      seed = seed + 1000L * rr)

    for (ff in seq_len(outer_k)) {
      message(" Outer fold ", ff, "/", outer_k)
      idx_test <- which(outer_foldid == ff)
      idx_train <- which(outer_foldid != ff)

      inner <- select_pipeline_inner(
        X[idx_train, , drop = FALSE], y[idx_train], group[idx_train],
        methods = methods, inner_k = inner_k,
        seed = seed + rr * 100L + ff
      )
      best_method <- inner$best
      selected <- c(selected, best_method)

      fit_outer <- fit_pipeline(
        best_method, X[idx_train, , drop = FALSE], y[idx_train],
        group[idx_train], seed = seed + rr * 100L + ff + 50L
      )
      pred_mat[idx_test, rr] <- predict_pipeline(
        fit_outer, X[idx_test, , drop = FALSE]
      )

      fold_log[[log_i]] <- data.frame(
        repeat_id = rr, outer_fold = ff, selected_method = best_method,
        inner_auc = unname(inner$auc[best_method]),
        n_train = length(idx_train), n_test = length(idx_test)
      )
      log_i <- log_i + 1L
    }
  }

  if (any(!is.finite(pred_mat))) {
    stop("Some outer-fold predictions are missing; inspect failed pipelines.")
  }

  repeat_auc <- apply(pred_mat, 2, function(s) safe_auc(y, s))
  mean_score <- rowMeans(pred_mat)

  ## MATCHED bootstrap confidence interval: mean of repeat-wise OOF AUCs,
  ## not the AUC of the average prediction. Group-resample at patient level.
  groups <- unique(group)
  set.seed(seed + 99331L)
  boot_mean_auc <- replicate(2000L, {
    sampled <- sample(groups, length(groups), replace=TRUE)
    idx <- unlist(lapply(sampled, function(g) which(group==g)),use.names=FALSE)
    mean(apply(pred_mat[idx,,drop=FALSE],2,
               function(scores) safe_auc(y[idx],scores)),na.rm=TRUE)
  })
  ci <- stats::quantile(boot_mean_auc, c(0.025,0.975), na.rm=TRUE)
  ## A SECOND, distinct statistic for the repeat-averaged OOF ROC plot.
  aggregated_auc <- safe_auc(y,mean_score)
  boot_aggregate <- replicate(2000L, {
    sampled <- sample(groups,length(groups),replace=TRUE)
    idx <- unlist(lapply(sampled,function(g) which(group==g)),use.names=FALSE)
    safe_auc(y[idx],mean_score[idx])
  })
  aggregate_ci <- stats::quantile(boot_aggregate,c(.025,.975),na.rm=TRUE)

  list(
    predictions = pred_mat,
    mean_oof_score = mean_score,
    repeat_auc = repeat_auc,
    mean_auc = mean(repeat_auc, na.rm = TRUE),
    sd_auc = sd(repeat_auc, na.rm = TRUE),
    cluster_boot_ci = ci,
    aggregated_OOF_auc = aggregated_auc,
    aggregated_OOF_ci = aggregate_ci,
    selected_methods = table(selected),
    fold_log = do.call(rbind, fold_log)
  )
}

## 9b. Preflight: every function must exist BEFORE starting expensive nested CV.
required_functions <- c("nested_cv", "fit_pipeline", "predict_pipeline",
                        "select_pipeline_inner", "make_group_foldid", "RunML")
not_defined <- required_functions[!vapply(required_functions, exists,
                               logical(1), mode = "function", inherits = TRUE)]
if (length(not_defined)) {
  stop("Functions missing before nested CV: ", paste(not_defined, collapse = ", "),
       ". Run/source the ENTIRE script, including sections 1-9.")
}

## 9c. Fail-fast diagnostic for the previously broken glmBoost pipelines ------
## This tests BOTH glmBoost as learner and as preselector, at the minimum
## training-partition size typical of nested CV. It takes place on TCGA only.
## It does not use GEO labels and does not replace full cross-validation.
RUN_GLMBOOST_PREFLIGHT <- TRUE
if (RUN_GLMBOOST_PREFLIGHT && !SMOKE_TEST) {
  message("\n*** PRE-FLIGHT: Testing glmBoost pipelines before costly nested CV ***")
  probe_methods <- intersect(
    methods, c("glmBoost", "RF+glmBoost", "glmBoost+Ridge",
               "glmBoost+Enet[alpha=0.2]", "glmBoost+LDA")
  )
  if (length(probe_methods) < 3L)
    stop("Preflight missing expected glmBoost models from latest methods.xlsx")
  p1 <- make_group_foldid(y_train, patient_id, k=3L, seed=9871L)
  pool <- which(p1 != 1L)
  p2 <- make_group_foldid(y_train[pool], patient_id[pool],
                          k=3L, seed=9872L)
  probe_train <- pool[p2 != 1L]
  probe_test <- pool[p2 == 1L]
  pf_rows <- vector("list",length(probe_methods))
  for (ii in seq_along(probe_methods)) {
    m <- probe_methods[ii]
    message("  glmBoost preflight ", ii, "/", length(probe_methods), ": ", m)
    err <- ""
    z <- tryCatch({
      f <- fit_pipeline(m, Train_expr[probe_train,,drop=FALSE],
                        y_train[probe_train], patient_id[probe_train],
                        seed=9000L + ii)
      pred <- predict_pipeline(f, Train_expr[probe_test,,drop=FALSE])
      if (length(pred) != length(probe_test) || any(!is.finite(pred)))
        stop("Preflight: invalid prediction length or nonfinite score")
      if (any(pred < -1e-8 | pred > 1+1e-8))
        stop("Preflight: predictions are not probabilities in [0,1]")
      list(n=length(f$selected), auc=safe_auc(y_train[probe_test],pred))
    }, error=function(e) {
      err <<- conditionMessage(e)
      record_error(paste0("glmBoost PRE-FLIGHT ",m), e)
      NULL
    })
    pf_rows[[ii]] <- data.frame(
      method=m, status=if(is.null(z)) "FAIL" else "PASS",
      selected_gene_count=if(is.null(z)) NA_integer_ else z$n,
      heldout_auc=if(is.null(z)) NA_real_ else z$auc,
      error=err, stringsAsFactors=FALSE
    )
  }
  preflight_table <- do.call(rbind,pf_rows)
  utils::write.csv(preflight_table,
    file.path(result_dir,"glmBoost_preflight.csv"),row.names=FALSE)
  if (any(preflight_table$status=="FAIL"))
    stop("glmBoost preflight failed. Do NOT start full nested CV. ",
         "Read Results_reanalysis_v7_formal/glmBoost_preflight.csv and run_errors.log")
  message("*** glmBoost preflight passed: ",length(probe_methods)," test pipelines ***\n")
}

## 10. Run nested CV on TCGA only ---------------------------------------------
## NOTE: with only 13 normal TCGA samples, estimates will be imprecise.
## Keep outer and inner folds patient-grouped; not an individual-sample 10-fold CV.
## Computational cost: 64 pipelines x 3 inner x 3 outer x repeats, plus
## selector fits and algorithm-specific tuning; start with 1 repeat as smoke test.
nested_res <- nested_cv(
  X = Train_expr, y = y_train, group = patient_id,
  methods = methods, outer_k = OUTER_K, inner_k = INNER_K,
  repeats = OUTER_REPEATS, seed = 20261112
)
saveRDS(nested_res, file.path(result_dir, "nested_CV_results.rds"))
write.csv(data.frame(metric=c("Mean_AUC_across_repeats", "AUC_of_mean_OOF_risk"),
                     AUC=c(nested_res$mean_auc,nested_res$aggregated_OOF_auc),
                     CI_lower=c(nested_res$cluster_boot_ci[1],nested_res$aggregated_OOF_ci[1]),
                     CI_upper=c(nested_res$cluster_boot_ci[2],nested_res$aggregated_OOF_ci[2]),
                     CI_method="Patient-cluster bootstrap of already fitted outer-fold predictions; conditional on models",
                     stringsAsFactors=FALSE),
          file.path(result_dir,"TCGA_nested_CV_performance_with_matched_CI.csv"),
          row.names=FALSE)
write.csv(data.frame(repeat_id = names(nested_res$repeat_auc),
                     AUC = as.numeric(nested_res$repeat_auc)),
          file.path(result_dir, "nested_CV_AUC_by_repeat.csv"),
          row.names = FALSE)
write.csv(as.data.frame(nested_res$selected_methods),
          file.path(result_dir, "nested_CV_selected_method_frequency.csv"),
          row.names = FALSE)
write.csv(nested_res$fold_log,
          file.path(result_dir, "nested_CV_fold_log.csv"),
          row.names = FALSE)

## Save outer out-of-fold scores for reproducible CI/ROC plots.
write.csv(data.frame(sample = rownames(Train_expr), patient = patient_id,
                     outcome = y_train, outer_oof_score = nested_res$mean_oof_score),
          file.path(result_dir, "TCGA_nested_oof_predictions.csv"),
          row.names = FALSE)

## 11. Select and lock the final pipeline using TCGA only ---------------------
final_selection <- select_pipeline_inner(
  Train_expr, y_train, patient_id, methods,
  inner_k = INNER_K, seed = 31415
)
final_method <- final_selection$best
message("Final method selected using TCGA only: ", final_method)

final_fit <- fit_pipeline(final_method, Train_expr, y_train,
                          patient_id, seed = 31416)
saveRDS(final_fit, file.path(result_dir, "final_locked_model.rds"))
write.csv(data.frame(method = names(final_selection$auc),
                     inner_OOF_AUC = as.numeric(final_selection$auc)),
          file.path(result_dir, "TCGA_only_inner_model_ranking.csv"),
          row.names = FALSE)

## Derive a single threshold from TCGA inner OOF predictions; never optimize
## the threshold separately in each GEO test cohort.
roc_train_oof <- pROC::roc(
  response = factor(as.character(y_train), levels = c("0", "1")),
  predictor = final_selection$best_oof,
  levels = c("0", "1"), direction = "<", quiet = TRUE
)
threshold <- as.numeric(pROC::coords(
  roc_train_oof, x = "best", best.method = "youden",
  ret = "threshold", transpose = FALSE
)[1])

## 12. External cohort evaluation ---------------------------------------------
## This is a retrospective cross-cohort assessment. IMPORTANT: your original
## script used all three GEO cohort AUCs to rank the candidate models. Because
## those labels have already influenced the historical model choice, these
## cohorts should not be described as completely untouched external validation
## unless a new, previously unused cohort is added.
Test_expr_z <- scale_external_by_cohort(Test_expr, cohort_test)

external_results <- list()
external_predictions <- list()
external_rocs <- list()
for (cc in unique(cohort_test)) {
  ii <- which(cohort_test == cc)
  score <- predict_pipeline(
    final_fit, Test_expr_z[ii, , drop = FALSE],
    already_scaled = TRUE
  )
  yy <- y_test[ii]

  roc_cc <- pROC::roc(
    response = factor(as.character(yy), levels = c("0", "1")),
    predictor = score, levels = c("0", "1"),
    direction = "<", quiet = TRUE
  )
  ci_cc <- pROC::ci.auc(roc_cc, method = "delong")
  external_rocs[[cc]] <- roc_cc
  external_predictions[[cc]] <- data.frame(
    sample = rownames(Test_expr)[ii], cohort = cc,
    outcome = yy, risk_score = as.numeric(score)
  )
  pred_class <- ifelse(score >= threshold, 1, 0)
  sensitivity <- sum(pred_class == 1 & yy == 1) / sum(yy == 1)
  specificity <- sum(pred_class == 0 & yy == 0) / sum(yy == 0)

  external_results[[cc]] <- data.frame(
    cohort = cc, n = length(ii),
    normal_n = sum(yy == 0), ESCC_n = sum(yy == 1),
    AUC = as.numeric(pROC::auc(roc_cc)),
    CI_lower = as.numeric(ci_cc[1]),
    CI_upper = as.numeric(ci_cc[3]),
    threshold_from_TCGA_OOF = threshold,
    sensitivity = sensitivity,
    specificity = specificity
  )
}
external_table <- do.call(rbind, external_results)
write.csv(external_table,
          file.path(result_dir, "cohort_specific_external_performance.csv"),
          row.names = FALSE)
write.csv(do.call(rbind, external_predictions),
          file.path(result_dir, "GEO_external_predictions.csv"),
          row.names = FALSE)
## Draw the essential figures immediately, before long 64-model extra scoring
## and bootstrap steps. These figures will exist even if those steps fail.
source(file.path(project_dir, "ESCC_plot_AUC_v7.R"), local = FALSE)
tryCatch(make_main_figures(result_dir), error = function(e) {
  record_error("main figure generation", e)
})

## Optional sensitivity analysis: apply the TCGA-derived scaler directly to
## raw GEO values. Only interpret this if the expression units/platforms are
## sufficiently harmonized. This is NOT interchangeable with cohort z-scoring.
external_train_scaler_results <- list()
for (cc in unique(cohort_test)) {
  ii <- which(cohort_test == cc)
  score <- predict_pipeline(
    final_fit, Test_expr[ii, , drop = FALSE],
    already_scaled = FALSE
  )
  external_train_scaler_results[[cc]] <- data.frame(
    cohort = cc, AUC_train_scaler = safe_auc(y_test[ii], score)
  )
}
write.csv(do.call(rbind, external_train_scaler_results),
          file.path(result_dir, "normalization_sensitivity_train_scaler.csv"),
          row.names = FALSE)

## 12b. Fit ALL 64 pipelines on TCGA; descriptive 4-cohort AUC + gene XLSX ---
## IMPORTANT: The original-style 4-cohort mean uses TCGA apparent AUC and
## GEO AUCs. Selecting a model based on this would reuse GEO labels and is
## optimistic; the TCGA-only selected model above remains the locked model.
## All 64 rows are retained, even if a pipeline genuinely fails.
if (RUN_ALL_MODEL_GEO_HEATMAP) {
  comparison_file <- file.path(result_dir,"AUC_64models_comparison.csv")
  cmp <- data.frame(Method=methods,
       TCGA_apparent_AUC=rep(NA_real_,length(methods)),
       TCGA_inner_OOF_AUC=as.numeric(final_selection$auc[methods]),
       GSE161533=rep(NA_real_,length(methods)),
       GSE23400=rep(NA_real_,length(methods)),
       GSE20347=rep(NA_real_,length(methods)),
       stringsAsFactors=FALSE)
  model_gene_registry <- data.frame(Method=methods,
          status=rep("NOT_RUN",length(methods)),
          error=rep("",length(methods)),stringsAsFactors=FALSE)
  model_gene_registry$genes_preselected <- replicate(length(methods), character(0), simplify=FALSE)
  model_gene_registry$genes_selected <- replicate(length(methods), character(0), simplify=FALSE)
  for (ii in seq_along(methods)) {
    m <- methods[ii]
    message("Full-TCGA 64-model fit + gene export: ",ii,"/",length(methods)," : ",m)
    err_msg <- ""
    fit_m <- tryCatch(
      fit_pipeline(m,Train_expr,y_train,patient_id,seed=82000L+ii),
      error=function(e) {
        err_msg <<- conditionMessage(e)
        record_error(paste0("full-TCGA fitting ",m),e)
        NULL
      })
    if (is.null(fit_m)) {
      model_gene_registry$status[ii] <- "FAILED"
      model_gene_registry$error[ii] <- err_msg
      next
    }
    model_gene_registry$status[ii] <- "SUCCESS"
    model_gene_registry$genes_preselected[[ii]] <- unique(as.character(fit_m$preselected))
    model_gene_registry$genes_selected[[ii]] <- unique(as.character(fit_m$selected))
    cmp$TCGA_apparent_AUC[ii] <- tryCatch(
      safe_auc(y_train,predict_pipeline(fit_m,Train_expr)),
      error=function(e) {record_error(paste0("TCGA apparent ",m),e); NA_real_})
    for (cc in expected_cohorts) {
      idx <- which(cohort_test==cc)
      cmp[ii,cc] <- tryCatch({
          preds <- predict_pipeline(fit_m,Test_expr_z[idx,,drop=FALSE],already_scaled=TRUE)
          safe_auc(y_test[idx],preds)
        },error=function(e) {
          record_error(paste0("GEO model=",m," cohort=",cc),e)
          NA_real_
        })
    }
  }
  orig_cols <- c("TCGA_apparent_AUC",expected_cohorts)
  oof_cols <- c("TCGA_inner_OOF_AUC",expected_cohorts)
  cmp$Mean_AUC_4Cohorts_original <- rowMeans(cmp[,orig_cols,drop=FALSE],na.rm=FALSE)
  cmp$Mean_AUC_4Cohorts_OOF <- rowMeans(cmp[,oof_cols,drop=FALSE],na.rm=FALSE)
  rank_complete <- function(v) {
    z <- rep(NA_integer_,length(v))
    ok <- which(is.finite(v))
    z[ok] <- rank(-v[ok],ties.method="min")
    z
  }
  cmp$Rank_4Cohorts_original <- rank_complete(cmp$Mean_AUC_4Cohorts_original)
  cmp$Rank_4Cohorts_OOF <- rank_complete(cmp$Mean_AUC_4Cohorts_OOF)
  cmp$TCGA_only_inner_rank <- rank_complete(cmp$TCGA_inner_OOF_AUC)
  cmp$Full_TCGA_fit_status <- model_gene_registry$status
  cmp$Full_TCGA_failure_reason <- model_gene_registry$error
  cmp$N_input_genes <- vapply(model_gene_registry$genes_preselected,length,integer(1))
  cmp$N_selected_or_used_genes <- vapply(model_gene_registry$genes_selected,length,integer(1))
  cmp$LAMB1_in_model <- vapply(model_gene_registry$genes_selected,
                                 function(x) "LAMB1" %in% x,logical(1))
  cmp$Selected_or_used_genes <- vapply(model_gene_registry$genes_selected,
                                         function(x) paste(x,collapse="; "), character(1))
  utils::write.csv(cmp,comparison_file,row.names=FALSE,na="")
  utils::write.csv(cmp[order(cmp$Rank_4Cohorts_original,na.last=TRUE),],
                   file.path(result_dir,"AUC_64models_ranked_4cohort_mean.csv"),row.names=FALSE,na="")
  utils::write.csv(cmp[order(cmp$TCGA_only_inner_rank,na.last=TRUE),],
                   file.path(result_dir,"AUC_64models_ranked_TCGA_only.csv"),row.names=FALSE,na="")
  write_models_xlsx(cmp,model_gene_registry,result_dir,colnames(Train_expr))
  # EXACT original ranking principle: average of TCGA and 3 GEO AUCs,
  # displayed with the same ComplexHeatmap blue-white-red gradient and mean bar.
  tryCatch(make_auc_heatmap_v6(result_dir,cmp,
       tcga_column="TCGA_apparent_AUC",mean_column="Mean_AUC_4Cohorts_original",
       name_prefix="AUC"), error=function(e) record_error("original-style AUC four-cohort plot",e))
  # Sensitivity: substitute TCGA inner-OOF AUC for the apparent training AUC.
  tryCatch(make_auc_heatmap_v6(result_dir,cmp,
       tcga_column="TCGA_inner_OOF_AUC",mean_column="Mean_AUC_4Cohorts_OOF",
       name_prefix="AUC_OOF_four_cohort"),error=function(e) record_error("OOF AUC heatmap",e))
  eligible <- which(is.finite(cmp$Mean_AUC_4Cohorts_original))
  if (length(eligible)) {
    desc_best <- eligible[which.max(cmp$Mean_AUC_4Cohorts_original[eligible])]
    writeLines(c(
      paste0("Four-cohort descriptive mean AUC top: ",cmp$Method[desc_best]),
      paste0("Mean (TCGA apparent + GEOs): ",cmp$Mean_AUC_4Cohorts_original[desc_best]),
      paste0("LAMB1 in fitted model: ",cmp$LAMB1_in_model[desc_best]),
      "WARNING: this ranking uses GEO labels and is NOT a valid independent-validation model-selection criterion."
      ),con=file.path(result_dir,"Legacy_four_cohort_top_model_README.txt"))
  }
  message("Completed 64 model AUC spreadsheets and original-style heatmaps.")
}

## 13. Bootstrap stability of refitted Enet(alpha=0.2) signature ----------
## Patient-level stratified bootstrap: patients with paired samples are sampled
## as units, and all samples from a selected patient remain together.
stratified_group_bootstrap <- function(y, group, seed = 1L) {
  set.seed(seed)
  group_levels <- unique(group)
  tab <- table(factor(group, levels = group_levels),
               factor(y, levels = c(0, 1)))
  profile <- apply(tab, 1, function(z) paste(z, collapse = "_"))
  strata <- split(rownames(tab), profile)
  sampled_groups <- unlist(lapply(strata, function(g) {
    sample(g, size = length(g), replace = TRUE)
  }), use.names = FALSE)
  idx <- unlist(lapply(sampled_groups, function(g) which(group == g)),
                use.names = FALSE)
  list(index = idx, group = group[idx])
}

enet_method <- "Enet[alpha=0.2]"
enet_original <- fit_pipeline(enet_method, Train_expr, y_train,
                              patient_id, seed = 2718)
refitted_enet_genes <- enet_original$selected
message("Number of genes selected by RE-FITTED full-TCGA Enet(alpha=0.2): ",
        length(refitted_enet_genes))
if (length(refitted_enet_genes) != 55L) {
  warning("Reanalysis selected ", length(refitted_enet_genes),
          " genes rather than the historical 55; do not force a fixed gene count.")
}
write.csv(data.frame(gene = refitted_enet_genes),
          file.path(result_dir, "refitted_full_TCGA_Enet_genes.csv"),
          row.names = FALSE)

gene_universe <- colnames(Train_expr)
selected_count <- setNames(rep(0L, length(gene_universe)), gene_universe)
sign_matrix <- matrix(NA_real_, nrow = length(gene_universe),
                      ncol = BOOTSTRAP_B,
                      dimnames = list(gene_universe, NULL))
bootstrap_sets <- vector("list", BOOTSTRAP_B)
successful <- 0L

for (bb in seq_len(BOOTSTRAP_B)) {
  if (bb %% 25L == 0L) message("Bootstrap ", bb, "/", BOOTSTRAP_B)
  boot <- stratified_group_bootstrap(y_train, patient_id, seed = 50000L + bb)
  fit_b <- tryCatch(
    fit_pipeline(enet_method,
                 Train_expr[boot$index, , drop = FALSE],
                 y_train[boot$index], boot$group,
                 seed = 60000L + bb),
    error = function(e) {
      record_error(paste0("bootstrap iteration=", bb), e)
      NULL
    }
  )
  if (is.null(fit_b)) next

  successful <- successful + 1L
  genes_b <- intersect(fit_b$selected, gene_universe)
  bootstrap_sets[[bb]] <- genes_b
  selected_count[genes_b] <- selected_count[genes_b] + 1L

  cf <- as.matrix(stats::coef(fit_b$fit))
  cf <- cf[setdiff(rownames(cf), "(Intercept)"), 1]
  sign_matrix[names(cf), bb] <- sign(cf)
}

if (successful < 0.8 * BOOTSTRAP_B) {
  warning("Fewer than 80% of bootstrap fits succeeded. Inspect convergence/errors.")
}
selection_frequency <- selected_count / max(successful, 1L)
n_selected <- rowSums(sign_matrix != 0, na.rm = TRUE)
n_positive <- rowSums(sign_matrix == 1, na.rm = TRUE)
n_negative <- rowSums(sign_matrix == -1, na.rm = TRUE)
direction_consistency <- ifelse(
  n_selected > 0,
  pmax(n_positive, n_negative) / n_selected,
  NA_real_
)  # computed only among nonzero coefficient selections

jaccard_to_original <- vapply(bootstrap_sets, function(s) {
  if (is.null(s)) return(NA_real_)
  den <- length(union(s, refitted_enet_genes))
  if (den == 0) return(NA_real_)
  length(intersect(s, refitted_enet_genes)) / den
}, numeric(1))

stability_table <- data.frame(
  gene = gene_universe,
  selected_in_refitted_full_TCGA_Enet = gene_universe %in% refitted_enet_genes,
  bootstrap_selected_n = as.integer(selected_count),
  bootstrap_selection_frequency = as.numeric(selection_frequency),
  coefficient_direction_consistency = as.numeric(direction_consistency),
  in_original55 = gene_universe %in% original55,
  LAMB1 = gene_universe == "LAMB1"
)
stability_table <- stability_table[
  order(stability_table$bootstrap_selection_frequency, decreasing = TRUE), ]
write.csv(stability_table,
          file.path(result_dir, "Enet_alpha02_gene_stability.csv"),
          row.names = FALSE)
write.csv(stability_table[stability_table$in_original55,,drop=FALSE],
          file.path(result_dir, "Original55_Enet_bootstrap_stability.csv"),
          row.names = FALSE)
pdf(file.path(result_dir, "Enet_alpha02_top30_bootstrap_frequency.pdf"),
    width = 8, height = 8)
top <- head(stability_table, 30)
barplot(rev(top$bootstrap_selection_frequency),
        names.arg = rev(top$gene), horiz = TRUE, las = 1,
        col = "grey45", border = NA, xlim = c(0, 1),
        xlab = "Bootstrap selection frequency",
        main = "Elastic Net alpha=0.2: top 30 genes")
abline(v = 0.8, lty = 2, col = "grey30")
dev.off()
write.csv(data.frame(
  successful_bootstrap = successful,
  requested_bootstrap = BOOTSTRAP_B,
  mean_jaccard_vs_refitted_Enet_gene_set = mean(jaccard_to_original, na.rm = TRUE),
  median_jaccard_vs_refitted_Enet_gene_set = median(jaccard_to_original, na.rm = TRUE)
), file.path(result_dir, "Enet_alpha02_stability_summary.csv"),
row.names = FALSE)

saveRDS(list(refitted_enet_genes = refitted_enet_genes,
             bootstrap_sets = bootstrap_sets,
             jaccard = jaccard_to_original,
             stability_table = stability_table),
        file.path(result_dir, "Enet_alpha02_bootstrap_stability.rds"))

## 14. Final audit outputs -----------------------------------------------------
writeLines(c(
  paste0("Training samples: ", nrow(Train_expr)),
  paste0("Training cases (1): ", sum(y_train == 1)),
  paste0("Training controls (0): ", sum(y_train == 0)),
  paste0("Unique TCGA patient groups: ", length(unique(patient_id))),
  paste0("Common genes analyzed: ", length(common_genes)),
  paste0("Candidate pipelines loaded: ", length(methods)),
  paste0("TCGA-only selected final method: ", final_method),
  if (exists("cmp") && any(is.finite(cmp$Mean_AUC_4Cohorts_original))) {
    ranked <- cmp[order(cmp$Rank_4Cohorts_original,na.last=TRUE),,drop=FALSE]
    paste0("Highest descriptive four-cohort mean (NOT independent validation): ",ranked$Method[1],
           " = ",round(ranked$Mean_AUC_4Cohorts_original[1],5),
           "; includes LAMB1=",ranked$LAMB1_in_model[1])
  } else "Descriptive four-cohort mean: unavailable",
  paste0("Full-TCGA Enet(alpha=0.2) selected genes: ", length(refitted_enet_genes)),
  paste0("Nested-CV mean AUC across repeats: ",
         round(nested_res$mean_auc, 4)),
  paste0("Nested-CV mean-repeat AUC matched cluster-bootstrap 95% CI: ",
         paste(round(nested_res$cluster_boot_ci, 4), collapse = " - "))
), con = file.path(result_dir, "analysis_summary.txt"))

capture.output(sessionInfo(),
               file = file.path(result_dir, "R_sessionInfo.txt"))
message("\nReanalysis finished. Figures and tables saved to: ", result_dir)
message("Important: GEO was used for model ranking in historical workflow; ",
        "do not call these cohorts completely untouched external validation.")
###############################################################################
