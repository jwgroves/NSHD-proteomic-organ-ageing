# ============================================================
# 1_Loading_and_cleaning_proteomic_data.R
# Purpose: Clean SomaScan v5.0 data and prepare organ-age inputs
# Inputs: proteomics.adat, sample_key.xlsx, agen09.csv, mortality.csv
# Outputs: prot_final.csv and meta_final.csv
# Author: James Groves
# Date: 2026-12-19
# ============================================================

library(dplyr)
library(readxl)
library(SomaDataIO)

# Use local filenames for the authorised extracts and linkage key.
inp <- Sys.getenv("PROTEOMICS_INPUT_DIR", unset = ".")
out <- Sys.getenv("PROTEOMICS_OUTPUT_DIR", unset = inp)

clean_id <- function(x) {
  sub("^([0-9]+)\\.0$", "\\1", trimws(as.character(x)))
}

#### CLEAN PROTEOMIC DATA ####

prot <- read_adat(file.path(inp, "proteomics.adat"))
prot_63 <- subset(prot, grepl("EB", SampleId))

# Scale shared analytes to the SomaScan v4.1 signal space.
# The bridge retains analytes specific to the 11K assay.
prot_lift <- lift_adat(prot_63, bridge = "11k_to_7k")
analytes <- getAnalytes(prot_lift)

prot_fin <- as.data.frame(prot_lift) %>%
  filter(RowCheck == "PASS") %>%
  select(SampleId, all_of(analytes))

names(prot_fin) <- sub("^seq\\.", "", names(prot_fin))
prot_fin <- prot_fin %>%
  mutate(SampleId = trimws(as.character(SampleId))) %>%
  filter(!is.na(SampleId), SampleId != "", !is.na(`10000.28`))

#### LINK PARTICIPANTS AND SELECT THE ANALYTICAL SAMPLE ####

# Maintain any sample-to-participant corrections in the local linkage key.
ids_only <- read_xlsx(file.path(inp, "sample_key.xlsx"), col_types = "text") %>%
  transmute(SampleId = trimws(SampleId), ID = clean_id(ntag1)) %>%
  filter(!is.na(SampleId), SampleId != "", !is.na(ID), ID != "") %>%
  distinct()

mort <- read.csv(
  file.path(inp, "mortality.csv"),
  fileEncoding = "UTF-8-BOM",
  colClasses = c(id = "character")
)
has_m_data <- mort %>%
  filter(!is.na(DTH2CEN2)) %>%
  pull(id) %>%
  clean_id()

prot_merged <- inner_join(prot_fin, ids_only, by = "SampleId") %>%
  filter(ID %in% has_m_data)

if (nrow(prot_merged) == 0L) {
  stop("No eligible proteomic samples matched the linkage key and mortality data.")
}
if (anyDuplicated(prot_merged$SampleId) || anyDuplicated(prot_merged$ID)) {
  stop("Duplicate samples or participant IDs remain in the analytical proteomic data.")
}

prot_merged <- prot_merged %>%
  arrange(SampleId) %>%
  select(ID, everything(), -SampleId)

#### PREPARE AGE AND SEX METADATA ####

ids_age_sex <- read.csv(
  file.path(inp, "agen09.csv"),
  colClasses = c(ntag1 = "character")
) %>%
  transmute(
    ID = clean_id(ntag1),
    Sex_F = case_when(sex == 1 ~ 0, sex == 2 ~ 1, TRUE ~ as.numeric(sex)),
    Age = as.numeric(AGEN09) / 12
  ) %>%
  filter(ID %in% prot_merged$ID) %>%
  distinct() %>%
  arrange(ID)

if (nrow(ids_age_sex) == 0L) {
  stop("No age and sex records matched the analytical proteomic sample.")
}
if (anyDuplicated(ids_age_sex$ID)) {
  stop("Conflicting age or sex records remain for participants in the proteomic sample.")
}

#### SAVE OUTPUTS ####

dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(prot_merged, file.path(out, "prot_final.csv"), row.names = FALSE)
write.csv(ids_age_sex, file.path(out, "meta_final.csv"), row.names = FALSE)

message("Proteomic records: ", nrow(prot_merged))
message("Matched metadata records: ", nrow(ids_age_sex))
