# R/dataprep_functions.R

library(here)
library(readxl)
library(tidyverse)
library(stringr)

# -----------------------------------------------------------
# 2) Generic: read meta Excel for a given study
# -----------------------------------------------------------
read_study_meta <- function(study_id) {
  # expects files like: 22140_22150 SysBio Exam Data GSE173955.xlsx
  file <- here("res/raw_data",
               glue::glue("22140_22150 SysBio Exam Data {study_id}.xlsx"))
  read_excel(file)
}

# -----------------------------------------------------------
# 3) GSE173955: clean metadata
# -----------------------------------------------------------
prep_GSE173955_meta <- function(meta = NULL) {
  if (is.null(meta)) {
    meta <- read_study_meta("GSE173955")
  }
  
  meta |>
    transmute(
      sample     = sample_id,
      replicate_per_condition =
        str_extract(title,
                    "(?<=Alzheimer's Disease_Biological replicate )[^,]+") |>
        toupper(),
      condition  =
        `Groups (manually annotated by you, e.g. "healtht", "Tumor" etc)`,
      gender     =
        str_extract(characteristics, "(?<=gender: )[^,]+") |>
        toupper(),
      age        =
        str_extract(characteristics, "(?<=age: )[^,]+") |>
        toupper()
    ) |>
    type_convert()
}

# -----------------------------------------------------------
# 4) Helper: explode 'characteristics' into wide columns
#    (works for any GEO-like "key: value,key2: value2" column)
# -----------------------------------------------------------
expand_characteristics_wide <- function(df,
                                        id_cols = c("study_id", "sample_id",
                                                    "title",
                                                    "Groups (manually annotated by you, e.g. \"healtht\", \"Tumor\" etc)")
) {
  df |>
    # keep stable id columns, plus characteristics
    select(all_of(id_cols), characteristics) |>
    # each "key: value" pair in its own row
    separate_rows(characteristics, sep = ",") |>
    separate(
      characteristics,
      into = c("key", "value"),
      sep = ":",
      fill = "right",
      extra = "merge"
    ) |>
    mutate(
      key   = str_trim(key),
      value = str_trim(value)
    ) |>
    pivot_wider(
      names_from  = key,
      values_from = value
    )
}

# -----------------------------------------------------------
# 5) GSE95587: full metadata expansion (characteristics → wide)
# -----------------------------------------------------------
prep_GSE95587_full <- function(meta = NULL) {
  if (is.null(meta)) {
    meta <- read_study_meta("GSE95587")
  }
  
  meta |>
    mutate(sample = sample_id) |>
    select(-sample_id) |>
    # expand 'characteristics' into proper columns (Sex, age at death, etc.)
    expand_characteristics_wide(
      id_cols = c("study_id", "sample", "title",
                  "Groups (manually annotated by you, e.g. \"healtht\", \"Tumor\" etc)")
    ) |>
    select(-study_id) |>
    type_convert()
}

# -----------------------------------------------------------
# 6) GSE95587: final cleaned meta in “harmonised” format
# -----------------------------------------------------------
prep_GSE95587_meta <- function(full = NULL) {
  if (is.null(full)) {
    full <- prep_GSE95587_full()
  }
  
  full |>
    mutate(
      gender = case_when(
        Sex == "F" ~ "FEMALE",
        Sex == "M" ~ "MALE",
        TRUE       ~ NA_character_
      ),
      condition  =
        `Groups (manually annotated by you, e.g. "healtht", "Tumor" etc)`,
      age         = `age at death`,
      braak_score = `braak score`
    ) |>
    select(sample, condition, gender, age,
           braak_score, rin_score, post_mortem_interval)
}

# -----------------------------------------------------------
# 7) Generic: load gene count matrices for a study
# -----------------------------------------------------------
load_gene_counts <- function(study_id) {
  iso <- loadIsoformCountMatrix(study_id)
  extractGeneCountMatrixFromIsoCounts(iso)
}