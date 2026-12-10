suppressPackageStartupMessages({

  library(data.table)

  library(yaml)

})



args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1L) {

  stop("Usage: Rscript extract_selected_lmm_coefficients.R /path/to/config.yml")

}



cfg <- yaml::read_yaml(args[[1]])

root <- cfg$project_root

lmm_dir <- file.path(root, "outputs_corrected", "lmm")

out_dir <- file.path(root, "outputs_corrected", "summary")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)



coef_file <- file.path(lmm_dir, "locked_test_coefficients.csv")

selected_file <- file.path(lmm_dir, "selected_configurations.csv")



if (!file.exists(coef_file)) stop("Missing: ", coef_file)

if (!file.exists(selected_file)) stop("Missing: ", selected_file)



co <- fread(coef_file)

selected <- fread(selected_file)



required_coef <- c("component", "target_id", "model_config", "term", "estimate")

missing_coef <- setdiff(required_coef, names(co))

if (length(missing_coef)) {

  stop("Coefficient file is missing columns: ", paste(missing_coef, collapse = ", "))

}



if (!"p.value" %in% names(co)) co[, p.value := NA_real_]

if (!"conf.low" %in% names(co)) co[, conf.low := NA_real_]

if (!"conf.high" %in% names(co)) co[, conf.high := NA_real_]

if ("effect" %in% names(co)) co <- co[effect == "fixed"]

co <- co[term != "(Intercept)"]



family_from_term <- function(x) {

  fifelse(grepl("^HHLU_", x), "HHLU",

    fifelse(x == "HII", "HII",

      fifelse(grepl("^GLCLU_", x), "GLCLU",

        fifelse(x == "WORLDPOP", "WorldPop", "Other")

      )

    )

  )

}



term_labels <- c(

  HHLU_agro = "agroforestry",

  HHLU_crop = "cropland",

  HHLU_past = "pasture",

  HHLU_prim = "primary vegetation",

  HHLU_secd = "secondary vegetation",

  HHLU_urbn = "urban land",

  HII = "Human Influence Index",

  WORLDPOP = "population density",

  GLCLU_tree_prop = "tree-cover proportion",

  GLCLU_tree_height = "mean tree height",

  GLCLU_tall15_prop = "trees at least 15 m",

  GLCLU_gt25_prop = "trees greater than 25 m",

  GLCLU_wet_tree_prop = "wetland-tree cover",

  GLCLU_shortveg_prop = "short vegetation",

  GLCLU_water_prop = "water",

  GLCLU_crop_prop = "cropland",

  GLCLU_built_prop = "built land"

)



scenario_labels <- c(

  RA_INVARIANT = "RA",

  PREDICTS = "PREDICTS",

  HHLU_0km_NA_fwd0__SCENARIO_ONLY = "A",

  HHLU_0km_NA_fwd0__INTERSECTION = "A_intersection_P",

  HHLU_0km_NA_fwd2__SCENARIO_ONLY = "A1",

  HHLU_0km_NA_fwd2__INTERSECTION = "A1_intersection_P",

  HHLU_3km_50pct_fwd0__SCENARIO_ONLY = "B",

  HHLU_3km_50pct_fwd0__INTERSECTION = "B_intersection_P",

  HHLU_3km_50pct_fwd2__SCENARIO_ONLY = "B1",

  HHLU_3km_50pct_fwd2__INTERSECTION = "B1_intersection_P",

  HHLU_3km_90pct_fwd0__SCENARIO_ONLY = "C",

  HHLU_3km_90pct_fwd0__INTERSECTION = "C_intersection_P",

  HHLU_3km_90pct_fwd2__SCENARIO_ONLY = "C1",

  HHLU_3km_90pct_fwd2__INTERSECTION = "C1_intersection_P"

)



co[, predictor_family := family_from_term(term)]

co[, coefficient_term := unname(term_labels[term])]

co[is.na(coefficient_term), coefficient_term := term]

co[, scenario := unname(scenario_labels[target_id])]

co[is.na(scenario), scenario := target_id]

co[, statistically_supported := is.finite(p.value) & p.value < 0.05]



# Count how many selected models contained each predictor family. This is kept

# separate from the number in which a coefficient was estimable because lme4

# may drop an algebraically redundant HHLU column.
family_names <- c("HHLU", "HII", "GLCLU", "WORLDPOP")

family_selected <- rbindlist(lapply(family_names, function(fam) {

  selected[, .(

    predictor_family = if (fam == "WORLDPOP") "WorldPop" else fam,

    selected_models_family = sum(vapply(

      strsplit(model_config, "+", fixed = TRUE),

      function(z) fam %in% z,

      logical(1)

    ))

  ), by = component]

}))



summary_table <- co[, .(

  models_with_coefficient = uniqueN(target_id),

  p_less_0_05_n = sum(statistically_supported, na.rm = TRUE),

  median_estimate = median(estimate, na.rm = TRUE),

  minimum_estimate = min(estimate, na.rm = TRUE),

  maximum_estimate = max(estimate, na.rm = TRUE)

), by = .(component, predictor_family, coefficient_term)]



summary_table <- merge(

  summary_table,

  family_selected,

  by = c("component", "predictor_family"),

  all.x = TRUE

)



setcolorder(summary_table, c(

  "component", "predictor_family", "coefficient_term",

  "selected_models_family", "models_with_coefficient", "p_less_0_05_n",

  "median_estimate", "minimum_estimate", "maximum_estimate"

))

setorder(summary_table, component, predictor_family, coefficient_term)



detail_cols <- intersect(c(

  "component", "scenario", "target_id", "model_config",

  "predictor_family", "coefficient_term", "term", "estimate",

  "std.error", "statistic", "df", "p.value", "conf.low", "conf.high",

  "statistically_supported"

), names(co))

detail_table <- co[, ..detail_cols]

setorder(detail_table, component, scenario, predictor_family, coefficient_term)



summary_path <- file.path(out_dir, "Table3_selected_LMM_coefficient_summary.csv")

detail_path <- file.path(out_dir, "TableS_selected_LMM_coefficients_by_scenario.csv")



fwrite(summary_table, summary_path)

fwrite(detail_table, detail_path)



cat("Wrote:\n")

cat("  ", summary_path, "\n", sep = "")

cat("  ", detail_path, "\n", sep = "")

cat("\nSelected-model coefficient summary:\n")

print(summary_table)



