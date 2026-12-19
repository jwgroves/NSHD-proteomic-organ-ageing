# ============================================================
# 9_UKB_analysis.R
# Purpose: Analyse organ age, alcohol intake and education in UK Biobank
# Inputs: dataset.RData and olink_brain_age_proteins.csv
# Output: UKB_results.xlsx
# Author: James Groves
# Date: 2026-12-19
# ============================================================

library(dplyr)
library(broom)

# Run from the input directory or set UKB_INPUT_DIR to its location.
inp <- Sys.getenv("UKB_INPUT_DIR", unset = ".")
out <- Sys.getenv("UKB_OUTPUT_DIR", unset = inp)

load(file.path(inp, "dataset.RData"))

#### BRAIN AGE AND ALCOHOL ####

model <- lm(
  as.numeric(BrainAge60) ~ as.factor(alc_cat) + as.numeric(age) + sex,
  data = dataset
)
brain_alc <- tidy(model, conf.int = TRUE)

# Educational qualifications by alcohol intake category.
dataset$obtained_gcse <- ifelse(dataset$educat == 1, 0, 1)
alc_edu <- as.data.frame(prop.table(
  table(
    alcohol_category = as.factor(dataset$alc_cat),
    obtained_gcse = dataset$obtained_gcse
  ),
  margin = 1
)) %>%
  arrange(alcohol_category, obtained_gcse)

# Reduced alcohol intake and brain age by recorded health group.
red_formula <- as.numeric(BrainAge60) ~ red + as.numeric(age) + sex

model <- lm(red_formula, data = dataset, subset = !is.na(health))
red_alc_all <- tidy(model, conf.int = TRUE)[2, ]

model <- lm(red_formula, data = dataset, subset = health == 3 | health == 4)
red_alc_hea <- tidy(model, conf.int = TRUE)[2, ]

model <- lm(red_formula, data = dataset, subset = health == 1 | health == 2)
red_alc_dis <- tidy(model, conf.int = TRUE)[2, ]

red_alc <- bind_rows(
  "All with recorded health" = red_alc_all,
  "Health codes 3 or 4" = red_alc_hea,
  "Health codes 1 or 2" = red_alc_dis,
  .id = "Health group"
)

#### BRAIN PROTEINS AND ALCOHOL ####

# The CSV supplies the protein column names after its first three columns.
# Protein measurements for the models are already in dataset.
olink <- read.csv(file.path(inp, "olink_brain_age_proteins.csv"), nrows = 0)
proteins <- names(olink)[-(1:3)]
if (!length(proteins)) {
  stop("The Olink input has no protein columns after its first three columns.")
}
missing_proteins <- setdiff(proteins, names(dataset))
if (length(missing_proteins)) {
  stop("Protein columns missing from dataset: ", paste(missing_proteins, collapse = ", "))
}

results <- lapply(proteins, function(protein) {
  formula <- reformulate(
    c("as.numeric(alc_cat)", "as.numeric(age)", "sex"),
    response = as.name(protein)
  )
  tidy(lm(formula, data = dataset), conf.int = TRUE)
})
names(results) <- proteins

proteins_df <- bind_rows(results, .id = "Prot") %>%
  filter(term == "as.numeric(alc_cat)") %>%
  mutate(
    padj_ukb = p.adjust(p.value, method = "BH"),
    sig_ukb = ifelse(padj_ukb < 0.05, 1, 0),
    `Entrez Gene Name` = toupper(Prot)
  )

#### CONVENTIONAL AGE AND EDUCATION ####

model <- lm(
  as.numeric(ConventionalAge60) ~ as.factor(educat) + as.numeric(age) + sex,
  data = dataset
)
edu_conv <- tidy(model, conf.int = TRUE)

model <- lm(
  as.numeric(ConventionalAge60) ~ as.factor(educat) * sex + as.numeric(age),
  data = dataset
)
edu_int <- tidy(model, conf.int = TRUE)

# Educational attainment within each sex.
edu_sex <- as.data.frame(prop.table(
  table(sex = dataset$sex, education_category = dataset$educat),
  margin = 1
)) %>%
  arrange(sex, education_category)

#### SAVE RESULTS ####

dir.create(out, recursive = TRUE, showWarnings = FALSE)

ukb_tables <- list(
  "Brain age and alcohol" = brain_alc,
  "Education by alcohol category" = alc_edu,
  "Reduced alcohol and brain age" = red_alc,
  "Brain proteins and alcohol" = proteins_df,
  "Conventional age and education" = edu_conv,
  "Education and sex interaction" = edu_int,
  "Education distribution by sex" = edu_sex
)

openxlsx::write.xlsx(
  ukb_tables,
  file = file.path(out, "UKB_results.xlsx"),
  overwrite = TRUE
)
