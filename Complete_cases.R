# ============================================================
# Complete_cases.R
# Purpose: Complete-case sensitivity analysis for the Aim 2 models
# Input: dataset_inc.RData
# Output: CC.xlsx
# Author: James Groves
# Date: 2026-12-19
# ============================================================

# Run from the input directory or set CC_INPUT_DIR to its location.
inp <- Sys.getenv("CC_INPUT_DIR", unset = ".")
out <- Sys.getenv("CC_OUTPUT_DIR", unset = inp)

load(file.path(inp, "dataset_inc.RData"))
dataset <- dataset[!is.na(dataset$BrainAge60), , drop = FALSE]

#### DERIVE EXPOSURES FROM OBSERVED COMPONENTS ####

# Define components before the derived measures that use them.
exposure_definitions <- list(
  high_ses = ~ ifelse(chsc %in% 0:3, 1, ifelse(chsc %in% 4:6, 0, NA)),
  obtained_gcse = ~ ifelse(lhqr %in% 0:2, 0, ifelse(lhqr %in% 3:9, 1, NA)),
  adolescent_overweight = ~ ifelse(
    (Sex_F == 1 & bmi61u > 23.5) | (Sex_F == 0 & bmi61u > 22.7), 1, 0
  ),
  packyrs = ~ packyr20 + packyr2025 + packyr2531 + packyr3136 + packyr3643 +
    packyr4353 + packyr5363,
  alcohol_intake = ~ ((avalc82u + avalc89u + avalc99u + avalc09u) / 4) * 7,
  active = ~ ifelse(
    ((exer82 %in% c(1, 2)) + (exer89x %in% c(1, 2)) +
       (exer99x %in% c(1, 2)) + (exer09x %in% c(1, 2))) >= 2, 1, 0
  ),
  eco16 = ~ ifelse(CROW15y == 1 | amenities == 1 | childSES == 1, 1, 0),
  eco36 = ~ ifelse(
    finance36 == 1 | employed36 == 1 | amenities26 == 1 | crow26 == 1 |
      work36 == 1, 1, 0
  ),
  eco4353 = ~ ifelse(work4353 == 1 | finance4353 == 1 | housecondition43 == 1, 1, 0),
  eco63 = ~ ifelse(work63 == 1 | finance63 == 1, 1, 0),
  phy = ~ ifelse(phy16 == 1, 1, 0),
  psyc16 = ~ ifelse(matsep == 1 | divorce16 == 1 | peers == 1, 1, 0),
  psyc36 = ~ ifelse(social36 == 1 | divorce36 == 1, 1, 0),
  psyc4353 = ~ ifelse(
    support4353 == 1 | lostcontact4353 == 1 | chdconflict4353 == 1 |
      divorce4353 == 1 | social4353 == 1, 1, 0
  ),
  psyc63 = ~ ifelse(
    support63 == 1 | lostcontact63 == 1 | chdconflict63 == 1 |
      divorce63 == 1 | social63 == 1, 1, 0
  ),
  childad_sum = ~ rowSums(cbind(eco16, psyc16, phy)),
  childad = ~ ifelse(childad_sum == 0, 0, 1),
  yadult36_sum = ~ rowSums(cbind(eco36, psyc36)),
  yadult36 = ~ ifelse(yadult36_sum == 0, 0, 1),
  midadult4353_sum = ~ rowSums(cbind(eco4353, psyc4353)),
  midadult4353 = ~ ifelse(midadult4353_sum == 0, 0, 1),
  lateadult63_sum = ~ rowSums(cbind(eco63, psyc63)),
  lateadult63 = ~ ifelse(lateadult63_sum == 0, 0, 1),
  adall = ~ rowSums(cbind(childad, yadult36, midadult4353, lateadult63))
)

for (variable in names(exposure_definitions)) {
  calculation <- exposure_definitions[[variable]][[2]]
  values <- as.numeric(eval(calculation, dataset))
  # Require every component, including those used in logical expressions.
  values[!complete.cases(dataset[all.vars(calculation)])] <- NA_real_
  dataset[[variable]] <- values
}

#### FIT COMPLETE-CASE MODELS ####

organs <- c("Conventional", "Brain", "Heart", "Lung",
            "Liver", "Kidney", "Immune", "Artery")

cc_rhs <- c(
  lowbwt = "lowbwt + chsc",
  high_ses = "high_ses",
  obtained_gcse = "obtained_gcse + chsc",
  adolescent_overweight = "adolescent_overweight + chsc",
  packyrs = "packyrs + chsc + sc1553",
  alcohol_intake = "alcohol_intake + chsc + sc1553",
  active = "active + chsc + sc1553",
  adall = "adall"
)

complete_case_results <- expand.grid(
  organ = organs, exposure = names(cc_rhs), stringsAsFactors = FALSE
)
columns <- c("estimate", "lower_95", "upper_95", "n")
complete_case_results[columns] <- NA_real_

for (row in seq_len(nrow(complete_case_results))) {
  outcome <- paste0(complete_case_results$organ[row], "Age60")
  exposure <- complete_case_results$exposure[row]
  model_formula <- as.formula(
    paste(outcome, "~", cc_rhs[[exposure]], "+ Sex_F + Age60")
  )

  model <- lm(model_formula, data = dataset, na.action = na.omit)
  model_columns <- model.matrix(model)
  term <- colnames(model_columns)[attr(model_columns, "assign") == 1]
  if (length(term) != 1L) {
    stop("Expected one exposure coefficient for ", exposure, " and ", outcome, ".")
  }

  complete_case_results[row, columns] <- c(
    coef(model)[[term]], confint(model, parm = term), nobs(model)
  )
}

#### SAVE RESULTS ####

dir.create(out, recursive = TRUE, showWarnings = FALSE)
openxlsx::write.xlsx(
  list("Complete-case estimates" = complete_case_results),
  file = file.path(out, "CC.xlsx"),
  overwrite = TRUE
)
