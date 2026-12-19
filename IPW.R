# ============================================================
# IPW.R
# Purpose: Inverse-probability-weighted sensitivity analyses for Aim 2
# Inputs: separately imputed included and non-included groups
# Outputs: IPW.xlsx and IPW_overlap.pdf
# Author: James Groves
# Date: 2026-12-19
# ============================================================

library(dplyr)
library(ggplot2)
library(mice)
library(sandwich)

# Run from the input directory or set IPW_INPUT_DIR to its location.
inp <- Sys.getenv("IPW_INPUT_DIR", unset = ".")
out <- Sys.getenv("IPW_OUTPUT_DIR", unset = inp)

load(file.path(inp, "imp_data_included.RData"))
load(file.path(inp, "imp_data_not_included.RData"))

if (imputed_data_inc$m != imputed_data_not_inc$m) {
  stop("The included and non-included groups must have the same number of imputations.")
}

#### COMBINE IMPUTATIONS ####


ipw_completed <- lapply(seq_len(imputed_data_inc$m), function(i) {
  a <- complete(imputed_data_inc, i)
  b <- complete(imputed_data_not_inc, i)
  a$included <- 1
  b$included <- 0
  bind_rows(a, b)
})

#### INVERSE-PROBABILITY WEIGHTS ####

ipw <- lapply(ipw_completed, function(d){
  
  g <- glm(included ~ sex + cogchild + factor(edu) + manual + own26 +
             factor(ten53) + mar53 + factor(SMOCatBU) + ob53,
           data = d, family = binomial(), na.action = na.fail)
  
  d$prob <- fitted(g)
  
  keep <- d$included == 1
  
  d$weight <- NA_real_
  
  d$weight[keep] <- mean(keep) / d$prob[keep]
  
  d
  
})

proteomic <- lapply(ipw, function(data) {
  data[!is.na(data$BrainAge60), ]
})
included_weights <- lapply(proteomic, function(data) data$weight)

#### WEIGHT DIAGNOSTICS ####

# Overlap

overlap <- bind_rows(lapply(ipw, function(data) {
  select(data, included, prob)
}), .id = "imputation")

overlap_plot <- ggplot(overlap, aes(factor(included), prob)) +
  geom_boxplot() +
  facet_wrap(~ as.integer(imputation), ncol = 6) +
  scale_x_discrete(labels = c("0" = "Other eligible members", "1" = "Proteomic sample")) +
  labs(x = NULL, y = "Estimated probability of inclusion") +
  theme_classic()

# Spread

spread <- bind_rows(lapply(included_weights, function(weight) {
  data.frame(
    min_weight = min(weight),
    median_weight = median(weight),
    p99_weight = unname(quantile(weight, 0.99)),
    max_weight = max(weight),
    above_5 = sum(weight > 5)
  )
}), .id = "imputation")

# Balance

balance <- bind_rows(lapply(ipw, function(data) {
  included <- !is.na(data$BrainAge60)
  
  weights <- data$weight[included]
  
  covariates <- data[c("cogchild", "manual", "own26", "mar53", "ob53")]
  
  # One column per category
  for (variable in c("sex", "edu", "ten53", "SMOCatBU")) {
    values <- as.character(data[[variable]])
    
    for (category in sort(unique(values))) {
      covariates[[paste(variable, category, sep = " = ")]] <- values == category
    }
  }
  
  proteomic <- covariates[included, ]
  
  # Raw values
  eligible <- sapply(covariates, mean)
  
  unweighted <- sapply(proteomic, mean)
  
  weighted <- sapply(proteomic, weighted.mean, w = weights)
  
  # Standardised differences
  eligible_sd <- sapply(covariates, sd)
  
  eligible_sd[eligible_sd == 0] <- NA_real_
  
  data.frame(
    term = names(covariates),
    eligible = eligible,
    unweighted = unweighted,
    weighted = weighted,
    before = abs(unweighted - eligible) / eligible_sd,
    after = abs(weighted - eligible) / eligible_sd,
    row.names = NULL
  )
}), .id = "imputation")

balance_summary <- balance |>
  group_by(term) |>
  summarise(
    eligible = median(eligible),
    unweighted = median(unweighted),
    weighted = median(weighted),
    before_med = median(before),
    after_med = median(after),
    after_max = max(after),
    n_imp = n(),
    .groups = "drop"
  ) |>
  arrange(desc(after_max))

# Effective sample size

ess <- sapply(included_weights, function(weights) {
  sum(weights)^2 / sum(weights^2)
})

ess_table <- data.frame(
  imputation = seq_along(ess),
  included_n = lengths(included_weights),
  ess = ess,
  ess_pct = 100 * ess / lengths(included_weights)
)

#### AIM 2 SENSITIVITY ANALYSES ####

ages <- paste0(c("Conventional", "Brain", "Heart", "Lung",
                 "Liver", "Kidney", "Immune", "Artery"), "Age60")

rhs <- c(
  lowbwt = "lowbwt + chsc",
  high_ses = "high_ses",
  obtained_gcse = "obtained_gcse + chsc",
  adolescent_overweight = "adolescent_overweight + chsc",
  packyrs = "packyrs + chsc + sc1553",
  alcohol_intake = "alcohol_intake + chsc + sc1553",
  active = "active + chsc + sc1553",
  adall = "adall"
)

pool_effect <- function(models, term, robust = FALSE) {
  estimates <- vapply(models, function(model) coef(model)[[term]], numeric(1))
  
  variances <- vapply(models, function(model) {
    covariance <- if (robust) vcovHC(model, type = "HC3") else vcov(model)
    covariance[term, term]
  }, numeric(1))
  
  first <- models[[1]]
  
  if (length(models) == 1) {
    estimate <- estimates[[1]]
    se <- sqrt(variances[[1]])
    df <- df.residual(first)
  } else {
    pooled <- pool.scalar(estimates, variances, n = nobs(first), k = first$rank)
    estimate <- pooled$qbar
    se <- sqrt(pooled$t)
    df <- pooled$df
  }
  
  margin <- qt(0.975, df) * se
  
  c(estimate, estimate - margin, estimate + margin, 2 * pt(-abs(estimate / se), df))
}

ipw_results <- expand.grid(age = ages, exposure = names(rhs), stringsAsFactors = FALSE)

result_cols <- c("beta_unw", "lower_unw", "upper_unw", "p_unw",
                 "beta_w", "lower_w", "upper_w", "p_w")

ipw_results[result_cols] <- NA_real_

for (row in seq_len(nrow(ipw_results))) {
  model_formula <- as.formula(paste(
    ipw_results$age[row], "~", rhs[[ipw_results$exposure[row]]], "+ Sex_F + Age60"
  ))
  
  unweighted <- lapply(proteomic, function(data) {
    lm(model_formula, data = data, na.action = na.fail)
  })
  
  weighted <- lapply(proteomic, function(data) {
    lm(model_formula, data = data, weights = weight, na.action = na.fail)
  })
  
  model_columns <- model.matrix(unweighted[[1]])
  
  term <- colnames(model_columns)[attr(model_columns, "assign") == 1]
  
  stopifnot(length(term) == 1)
  
  ipw_results[row, result_cols] <- c(
    pool_effect(unweighted, term),
    pool_effect(weighted, term, robust = TRUE)
  )
}

#### SAVE RESULTS ####

dir.create(out, recursive = TRUE, showWarnings = FALSE)

ipw_tables <- list(
  "Covariate balance" = balance_summary,
  "Effective sample size" = ess_table,
  "Weight distribution" = spread,
  "Weighted and unweighted" = ipw_results
)

openxlsx::write.xlsx(
  ipw_tables,
  file = file.path(out, "IPW.xlsx"),
  overwrite = TRUE
)

ggsave(
  filename = file.path(out, "IPW_overlap.pdf"),
  plot = overlap_plot,
  width = 16,
  height = 11
)
