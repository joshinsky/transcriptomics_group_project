# R/dataprep_functions.R

library("readxl")
library("tidyverse")



# -----------------------------------------------------------
# 3) GSE173955: clean metadata
# -----------------------------------------------------------
prep_GSE173955_meta <- function(file = "res/raw_data/22140_22150 SysBio Exam Data GSE173955.xlsx") {
    meta <-  read_excel(file)
    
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
    type_convert() |>
    mutate(age_standardized = (age - mean(age))/sd(age))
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
    dplyr::select(all_of(id_cols), characteristics) |>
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
prep_GSE95587_full <- function(file = "res/raw_data/22140_22150 SysBio Exam Data GSE95587.xlsx") {
  meta <- read_excel(file)

  meta |>
    mutate(sample = sample_id) |>
    dplyr::select(!sample_id) |>
   # expand 'characteristics' into proper columns (Sex, age at death, etc.)
    expand_characteristics_wide(
      id_cols = c("study_id", "sample", "title",
                  "Groups (manually annotated by you, e.g. \"healtht\", \"Tumor\" etc)")
    ) |>
    dplyr::select(!study_id) |>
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
    dplyr::select(sample, condition, gender, age,
           braak_score, rin_score, post_mortem_interval) |>
    mutate(age_standardized = (age - mean(age))/sd(age)) |>
    filter((condition == "Healthy" & braak_score %in% c("I", "II", "III")) | (condition == "Disease" & braak_score %in% c("VI")))
}

