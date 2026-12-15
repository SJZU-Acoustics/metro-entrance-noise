suppressPackageStartupMessages({
  library(tidyverse)
})

# Paths are relative to the repository root; Rscript run_all.R runs every module there.
data_dir <- file.path("intermediate", "clean")
out_dir <- file.path("intermediate", "analysis")
if (!dir.exists(data_dir)) stop("Run from the repository root after code/load_data.py has built intermediate/clean/", call. = FALSE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

make_folds <- function(n, k = 5, repeats = 100, seed = 20260529) {
  set.seed(seed)
  folds <- vector("list", repeats * k)
  idx <- 1
  for (r in seq_len(repeats)) {
    fold_id <- sample(rep(seq_len(k), length.out = n))
    for (fold in seq_len(k)) {
      folds[[idx]] <- list(rep_id = r, fold = fold, test = which(fold_id == fold))
      idx <- idx + 1
    }
  }
  folds
}

fit_predict_lm <- function(x, y, train_idx, test_idx) {
  x_train <- x[train_idx, , drop = FALSE]
  x_test <- x[test_idx, , drop = FALSE]
  keep <- apply(x_train, 2, function(col) sd(col, na.rm = TRUE) > 0)
  x_train <- x_train[, keep, drop = FALSE]
  x_test <- x_test[, keep, drop = FALSE]
  design_train <- cbind("(Intercept)" = 1, x_train)
  design_test <- cbind("(Intercept)" = 1, x_test)
  fit <- lm.fit(design_train, y[train_idx])
  coef <- fit$coefficients
  coef[is.na(coef)] <- 0
  as.numeric(design_test %*% coef)
}

cv_rmse <- function(x, y, folds) {
  preds <- rep(NA_real_, length(y))
  records <- vector("list", length(folds))
  for (i in seq_along(folds)) {
    test_idx <- folds[[i]]$test
    train_idx <- setdiff(seq_along(y), test_idx)
    pred <- fit_predict_lm(x, y, train_idx, test_idx)
    records[[i]] <- tibble(
      rep_id = folds[[i]]$rep_id,
      fold = folds[[i]]$fold,
      rmse = sqrt(mean((y[test_idx] - pred)^2, na.rm = TRUE))
    )
    preds[test_idx] <- pred
  }
  bind_rows(records)
}

full_fit_stats <- function(x, y) {
  keep <- apply(x, 2, function(col) sd(col, na.rm = TRUE) > 0)
  x <- x[, keep, drop = FALSE]
  design <- cbind("(Intercept)" = 1, x)
  fit <- lm.fit(design, y)
  fitted <- as.numeric(design %*% replace(fit$coefficients, is.na(fit$coefficients), 0))
  rss <- sum((y - fitted)^2, na.rm = TRUE)
  tss <- sum((y - mean(y, na.rm = TRUE))^2, na.rm = TRUE)
  r2 <- 1 - rss / tss
  p <- fit$rank - 1
  n <- length(y)
  adj_r2 <- 1 - (1 - r2) * (n - 1) / max(n - p - 1, 1)
  tibble(n = n, p = p, r2 = r2, adj_r2 = adj_r2, full_rmse = sqrt(mean((y - fitted)^2, na.rm = TRUE)))
}

noise <- read_csv(file.path(data_dir, "noise_metrics_station.csv"), show_col_types = FALSE) %>%
  select(station_key, laeq_24h_leq_db_a, lday_leq_db_a, lnight_leq_db_a, lpeak_leq_db_a, linter_peak_leq_db_a)
master <- read_csv(file.path(data_dir, "station_master.csv"), show_col_types = FALSE) %>%
  mutate(poi_total_density_300m = rowSums(across(ends_with("_poi_density_300m")), na.rm = TRUE))
data <- left_join(master, noise, by = "station_key")

outcomes <- c("laeq_24h_leq_db_a", "lday_leq_db_a", "lnight_leq_db_a", "lpeak_leq_db_a", "linter_peak_leq_db_a")
outcome_labels <- c(
  laeq_24h_leq_db_a = "LAeq_24h",
  lday_leq_db_a = "Lday",
  lnight_leq_db_a = "Lnight",
  lpeak_leq_db_a = "Lpeak",
  linter_peak_leq_db_a = "Linter-peak"
)
env_vars <- c(
  "`100m_urban_arterial_road_density_m_m`",
  "`500m_parks_green_space_land_pct`",
  "`500m_residential_land_pct`",
  "`500m_commercial_services_land_pct`",
  "`300m_parks_green_space_land_pct`",
  "`100m_shannon_entropy_index`",
  "poi_total_density_300m",
  "`500_ndvi`"
)
performance <- list()
fold_records <- list()

for (outcome in outcomes) {
  terms <- list(environment = paste(env_vars, collapse = " + "))
  needed <- unique(unlist(str_extract_all(paste(terms, collapse = " + "), "`[^`]+`|[A-Za-z0-9_]+")))
  needed <- str_remove_all(needed, "`")
  needed <- setdiff(needed, c("1"))
  model_data <- data %>%
    select(all_of(c(outcome, needed))) %>%
    drop_na()
  y <- model_data[[outcome]]
  folds <- make_folds(length(y), k = 5, repeats = 100)
  for (model_name in names(terms)) {
    rhs <- terms[[model_name]]
    if (rhs == "1") {
      x <- matrix(numeric(0), nrow = length(y), ncol = 0)
    } else {
      x <- model.matrix(as.formula(paste("~", rhs)), data = model_data)[, -1, drop = FALSE]
    }
    cv <- cv_rmse(x, y, folds)
    stats <- full_fit_stats(x, y)
    performance[[length(performance) + 1]] <- stats %>%
      mutate(
        outcome = outcome,
        outcome_label = outcome_labels[[outcome]],
        model = model_name,
        cv_rmse_mean = mean(cv$rmse),
        cv_rmse_sd = sd(cv$rmse),
        cv_rmse_median = median(cv$rmse)
      )
    fold_records[[length(fold_records) + 1]] <- cv %>%
      mutate(outcome = outcome, model = model_name)
  }
}

perf <- bind_rows(performance) %>%
  relocate(outcome, outcome_label, model)
folds_out <- bind_rows(fold_records)
write_csv(perf, file.path(out_dir, "21_domain_cv__model_performance.csv"))
