# ======================================================================
# STEP 08 ??? BIOME COEFFICIENT + RECIPROCAL TRANSFER SENSITIVITY
# ALL_MINUS_ONE: train on all other biomes, test the named biome.
# ONLY_ONE: train on the named biome, test all other biomes.
# Requires the updated 07_model_functions.R with original-scale metrics.
# ======================================================================
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))
source(file.path("R", "07_model_functions.R"))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr)
  library(ggplot2); library(scales)
})

# Transfer-screening thresholds. These flag robust results; they do not remove
# models or coefficients from the complete sensitivity outputs.
MIN_TEST_OBS_REQUIRED <- 20L
MIN_TEST_STUDIES_REQUIRED <- 3L
MIN_R2_ORIGINAL <- 0
MIN_CORRELATION <- 0.30
MAX_ABSOLUTE_BIAS <- 0.05
MIN_SCENARIO_PASS_PROPORTION <- 0.60
MIN_VALID_SCENARIOS <- 7L
MIN_CONFIGURATIONS_PASSING <- 2L

targets <- read_csv(file.path(DIRS$step04,"data","bii_PRIMARY_reference_pools_raw.csv"),show_col_types=FALSE)
pred <- read_csv(file.path(DIRS$step05,"data","site_predictors.csv"),show_col_types=FALSE) |> filter(observation_year>=2001)
targets <- targets |> semi_join(pred,by=c("site_id","study_id"))
ra <- targets |> select(site_id,study_id,RA_raw) |> distinct() |> inner_join(pred,by=c("site_id","study_id"))
cs <- targets |>
  inner_join(pred,by=c("site_id","study_id"),suffix=c("","_pred"))

# Keep one canonical grouping column after the join.  Earlier versions used
# the default .x/.y suffixes, so `biome` disappeared and the Cs loop silently
# generated no sensitivity groups.
if (!"biome" %in% names(cs) && "biome_pred" %in% names(cs)) {
  cs <- cs |> rename(biome=biome_pred)
}
if (!"biome" %in% names(cs)) {
  stop("Cs data contain no `biome` column after joining predictors")
}

message("[Cs BIOME] ",n_distinct(cs$target_id)," targets; ",
        n_distinct(cs$biome,na.rm=TRUE)," biome groups")
n_total_cs_targets <- n_distinct(cs$target_id)
r <- list(run_sensitivity(ra,"RA_raw","RA","RA_INVARIANT","biome"))
for(tid in unique(na.omit(cs$target_id))) {
  message("[Cs BIOME] target: ",tid)
  r <- c(r,list(run_sensitivity(
    filter(cs,target_id==tid),"Cs_unweighted_raw","Cs",tid,"biome"
  )))
}
dir.create(DIRS$step08,recursive=TRUE,showWarnings=FALSE)

# Remove exact model/test duplicates before writing.  The previous biome table
# contained every valid Cs combination twice.
result_tables <- lapply(c("coefficients","metrics","status","predictions"),function(nm) {
  bind_rows(lapply(r,`[[`,nm)) |> distinct()
})
names(result_tables) <- c("coefficients","metrics","status","predictions")
for(nm in names(result_tables)) write_csv_safe(
  result_tables[[nm]],file.path(DIRS$step08,paste0("biome_sensitivity_",nm,".csv"))
)

# ----------------------------------------------------------------------
# Row-level biome transfer tests
# ----------------------------------------------------------------------
ranked <- result_tables$metrics |>
  filter(status=="COMPLETED",prediction_status=="COMPLETED") |>
  mutate(
    adequate_test_observations=n_test>=MIN_TEST_OBS_REQUIRED,
    adequate_test_studies=n_test_studies>=MIN_TEST_STUDIES_REQUIRED,
    positive_R2=is.finite(R2_test_original) & R2_test_original>MIN_R2_ORIGINAL,
    adequate_correlation=is.finite(cor_test_original) & cor_test_original>MIN_CORRELATION,
    limited_bias=is.finite(bias_test_original) & abs(bias_test_original)<=MAX_ABSOLUTE_BIAS,
    individual_transfer_pass=adequate_test_observations & adequate_test_studies &
      positive_R2 & adequate_correlation & limited_bias
  ) |>
  arrange(response,model_config,sensitivity,target_id,
          desc(individual_transfer_pass),desc(R2_test_original),
          desc(cor_test_original),abs(bias_test_original),MAE_test_original) |>
  group_by(response,model_config,sensitivity,target_id) |>
  mutate(rank_within_target=row_number()) |>
  ungroup()
write_csv_safe(ranked,file.path(DIRS$step08,"biome_transfer_ranked_by_target.csv"))

# ----------------------------------------------------------------------
# Consistency across Cs reference scenarios within each model configuration
# ----------------------------------------------------------------------
biome_config_summary <- ranked |>
  group_by(response,model_config,sensitivity,group) |>
  summarise(
    n_valid_tests=n(),
    n_targets=n_distinct(target_id),
    n_individual_passes=sum(individual_transfer_pass,na.rm=TRUE),
    scenario_pass_proportion=mean(individual_transfer_pass,na.rm=TRUE),
    median_R2_original=median(R2_test_original,na.rm=TRUE),
    median_MAE_original=median(MAE_test_original,na.rm=TRUE),
    median_absolute_bias=median(abs(bias_test_original),na.rm=TRUE),
    median_correlation=median(cor_test_original,na.rm=TRUE),
    proportion_R2_positive=mean(R2_test_original>0,na.rm=TRUE),
    proportion_correlation_over_0_3=mean(cor_test_original>0.3,na.rm=TRUE),
    proportion_correlation_over_0_5=mean(cor_test_original>0.5,na.rm=TRUE),
    .groups="drop"
  ) |>
  mutate(
    consistent_across_scenarios=case_when(
      response=="Cs" ~ n_targets>=MIN_VALID_SCENARIOS &
        scenario_pass_proportion>=MIN_SCENARIO_PASS_PROPORTION,
      response=="RA" ~ scenario_pass_proportion==1,
      TRUE ~ FALSE
    ),
    adequate_scenario_coverage=case_when(
      response=="Cs" ~ n_targets>=MIN_VALID_SCENARIOS,
      response=="RA" ~ n_targets>=1L,
      TRUE ~ FALSE
    )
  ) |>
  group_by(response,model_config,sensitivity) |>
  arrange(desc(median_R2_original),desc(median_correlation),median_MAE_original,.by_group=TRUE) |>
  mutate(overall_rank=row_number()) |>
  ungroup()
write_csv_safe(biome_config_summary,
               file.path(DIRS$step08,"biome_transfer_by_configuration.csv"))

# ----------------------------------------------------------------------
# Final robustness across HHLU_ONLY, HII_ONLY and HHLU_HII
# ----------------------------------------------------------------------
biome_robustness_summary <- biome_config_summary |>
  group_by(response,sensitivity,group) |>
  summarise(
    n_configurations_evaluated=n_distinct(model_config),
    n_configurations_passing=sum(consistent_across_scenarios,na.rm=TRUE),
    total_individual_passes=sum(n_individual_passes,na.rm=TRUE),
    maximum_valid_scenarios=max(n_targets,na.rm=TRUE),
    passing_configurations=paste(model_config[consistent_across_scenarios],collapse="; "),
    best_median_R2=max(median_R2_original,na.rm=TRUE),
    best_median_correlation=max(median_correlation,na.rm=TRUE),
    lowest_median_MAE=min(median_MAE_original,na.rm=TRUE),
    lowest_median_absolute_bias=min(median_absolute_bias,na.rm=TRUE),
    .groups="drop"
  ) |>
  mutate(
    robust_across_predictor_configurations=n_configurations_passing>=MIN_CONFIGURATIONS_PASSING,
    final_transfer_classification=case_when(
      robust_across_predictor_configurations ~ "Robust transfer",
      n_configurations_passing==1L ~ "Configuration-dependent transfer",
      total_individual_passes>0L ~ "Scenario-specific transfer",
      TRUE ~ "No consistent transfer"
    )
  ) |>
  arrange(response,sensitivity,desc(robust_across_predictor_configurations),
          desc(n_configurations_passing),desc(best_median_R2),desc(best_median_correlation))
write_csv_safe(biome_robustness_summary,
               file.path(DIRS$step08,"biome_transfer_robustness_summary.csv"))

# Record the exact decision rules alongside the results.
thresholds <- tibble::tibble(
  criterion=c("minimum held-out observations","minimum held-out studies",
              "minimum original-scale R2","minimum original-scale correlation",
              "maximum absolute original-scale bias",
              "minimum scenario pass proportion","minimum valid Cs scenarios",
              "minimum passing configurations"),
  value=c(MIN_TEST_OBS_REQUIRED,MIN_TEST_STUDIES_REQUIRED,MIN_R2_ORIGINAL,
          MIN_CORRELATION,MAX_ABSOLUTE_BIAS,MIN_SCENARIO_PASS_PROPORTION,
          MIN_VALID_SCENARIOS,MIN_CONFIGURATIONS_PASSING)
)
write_csv_safe(thresholds,file.path(DIRS$step08,"biome_transfer_thresholds.csv"))

# ======================================================================
# PAPER TABLES
# ======================================================================

# Compact table: one row per response, direction and biome.
table_main <- biome_robustness_summary |>
  transmute(
    response,
    transfer_test=ifelse(sensitivity=="ALL_MINUS_ONE",
                         "Biome omitted and predicted","Biome used alone to predict all others"),
    biome=group,
    valid_scenarios_maximum=maximum_valid_scenarios,
    individual_scenario_configuration_passes=total_individual_passes,
    configurations_passing=n_configurations_passing,
    best_median_R2_original=best_median_R2,
    best_median_correlation,
    lowest_median_MAE_original=lowest_median_MAE,
    lowest_median_absolute_bias,
    interpretation=final_transfer_classification
  ) |>
  arrange(response,transfer_test,
          factor(interpretation,levels=c("Robust transfer","Configuration-dependent transfer",
                                         "Scenario-specific transfer","No consistent transfer")),
          desc(best_median_R2_original))
write_csv_safe(table_main,file.path(DIRS$step08,"Table_main_biome_transfer_summary.csv"))

# Best-supported individual results that pass every row-level criterion.
table_passes <- ranked |>
  filter(individual_transfer_pass) |>
  transmute(
    response,
    transfer_test=ifelse(sensitivity=="ALL_MINUS_ONE",
                         "Biome omitted and predicted","Biome used alone to predict all others"),
    biome=group,target_id,model_config,n_test,n_test_studies,
    R2_original=R2_test_original,MAE_original=MAE_test_original,
    bias_original=bias_test_original,correlation=cor_test_original
  ) |>
  arrange(response,transfer_test,desc(R2_original),desc(correlation))
write_csv_safe(table_passes,file.path(DIRS$step08,"Table_main_passing_biome_scenarios.csv"))

# Complete configuration-level table for supplementary material.
write_csv_safe(biome_config_summary,
               file.path(DIRS$step08,"TableS_biome_transfer_all_configurations.csv"))

# ======================================================================
# PAPER FIGURES
# ======================================================================
# ======================================================================
# STEP 08B ??? PLOT BIOME TRANSFER FIGURES FROM COMPLETED STEP 08 TABLES
# No models are fitted here. Safe to rerun independently.
# ======================================================================
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))

required <- c("dplyr","tidyr","readr","ggplot2","scales","patchwork")
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install required packages: ",paste(missing,collapse=", "))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr)
  library(ggplot2); library(scales); library(patchwork)
})

STEP08 <- DIRS$step08
FIG_DIR <- file.path(STEP08,"figures")
dir.create(FIG_DIR,recursive=TRUE,showWarnings=FALSE)
PAPER_DPI <- if(exists("PLOT_DPI")) PLOT_DPI else 400

config_summary <- read_csv(
  file.path(STEP08,"biome_transfer_by_configuration.csv"),
  show_col_types=FALSE
)

required_columns <- c(
  "response","model_config","sensitivity","group","n_targets",
  "n_individual_passes","median_R2_original","median_MAE_original",
  "median_absolute_bias","median_correlation","adequate_scenario_coverage"
)
missing_columns <- setdiff(required_columns,names(config_summary))
if(length(missing_columns)) stop(
  "biome_transfer_by_configuration.csv lacks: ",
  paste(missing_columns,collapse=", "),
  ". Rerun the updated Step 08 first."
)

MODEL_CONFIGS_PLOT <- c("HHLU_ONLY","HII_ONLY","HHLU_HII")
MIN_R2_DISPLAY <- -1
MAX_R2_DISPLAY <- 0.4

make_component_figure <- function(component) {
  d0 <- config_summary |> filter(response==component)
  if(!nrow(d0)) stop("No ",component," rows in biome transfer summary")
  
  total_targets <- if(component=="Cs")
    max(d0$n_targets,na.rm=TRUE) else 1L
  
  # Use ALL_MINUS_ONE performance to establish one shared biome order.
  biome_order <- d0 |>
    filter(sensitivity=="ALL_MINUS_ONE") |>
    group_by(group) |>
    summarise(best_R2=max(median_R2_original,na.rm=TRUE),.groups="drop") |>
    arrange(best_R2) |>
    pull(group)
  biome_order <- unique(c(biome_order,setdiff(unique(d0$group),biome_order)))
  
  prepare_panel <- function(direction) {
    observed <- d0 |> filter(sensitivity==direction)
    grid <- tidyr::expand_grid(
      group=biome_order,
      model_config=MODEL_CONFIGS_PLOT
    )
    grid |>
      left_join(observed,by=c("group","model_config")) |>
      mutate(
        group=factor(group,levels=biome_order),
        model_config=factor(model_config,levels=MODEL_CONFIGS_PLOT),
        R2_plot=pmax(MIN_R2_DISPLAY,pmin(MAX_R2_DISPLAY,median_R2_original)),
        coverage=case_when(
          is.na(n_targets) ~ "No valid model",
          adequate_scenario_coverage %in% TRUE ~ "Adequate coverage",
          TRUE ~ "Limited coverage"
        ),
        coverage=factor(coverage,
                        levels=c("Adequate coverage","Limited coverage","No valid model")),
        tile_label=case_when(
          is.na(n_targets) ~ "No model",
          component=="Cs" ~ paste0(
            "R??=",sprintf("%.2f",median_R2_original),
            "\nr=",sprintf("%.2f",median_correlation),
            "\n",n_individual_passes,"/",n_targets," pass",
            "\n",n_targets,"/",total_targets," valid"
          ),
          TRUE ~ paste0(
            "R??=",sprintf("%.2f",median_R2_original),
            "\nr=",sprintf("%.2f",median_correlation),
            "\n",n_individual_passes,"/",n_targets," pass"
          )
        ),
        text_colour=ifelse(is.finite(R2_plot)&R2_plot< -0.55,"white","black")
      )
  }
  
  panel_plot <- function(z,panel_title) {
    ggplot(z,aes(model_config,group))+
      geom_tile(aes(fill=R2_plot,colour=coverage),linewidth=.9)+
      geom_text(data=filter(z,text_colour=="black"),aes(label=tile_label),
                size=2.5,lineheight=.88,colour="black")+
      geom_text(data=filter(z,text_colour=="white"),aes(label=tile_label),
                size=2.5,lineheight=.88,colour="white")+
      scale_x_discrete(drop=FALSE)+
      scale_y_discrete(drop=FALSE)+
      scale_fill_gradient2(
        low="#9E2A2B",mid="white",high="#2166AC",midpoint=0,
        limits=c(MIN_R2_DISPLAY,MAX_R2_DISPLAY),oob=scales::squish,
        na.value="grey95",name="Median test R??\n(capped at ???1)"
      )+
      scale_colour_manual(
        values=c("Adequate coverage"="black",
                 "Limited coverage"="grey65",
                 "No valid model"="grey88"),drop=FALSE,name="Coverage"
      )+
      labs(title=panel_title,x=NULL,y=NULL)+
      theme_bw(base_size=9)+
      theme(panel.grid=element_blank(),axis.text.x=element_text(angle=35,hjust=1),
            plot.title=element_text(face="bold"),legend.position="bottom")
  }
  
  a_data <- prepare_panel("ALL_MINUS_ONE")
  b_data <- prepare_panel("ONLY_ONE")
  write_csv_safe(bind_rows(
    mutate(a_data,panel="ALL_MINUS_ONE"),
    mutate(b_data,panel="ONLY_ONE")
  ),file.path(STEP08,paste0(component,"_biome_transfer_figure_data.csv")))
  
  p_a <- panel_plot(a_data,"A  Omitted biome predicted")
  p_b <- panel_plot(b_data,"B  Single biome predicts all others")
  
  (p_a+p_b+patchwork::plot_layout(guides="collect")) &
    theme(legend.position="bottom")
}

p_cs <- make_component_figure("Cs")+
  patchwork::plot_annotation(
    title="Compositional-similarity transferability across biomes",
    subtitle="Cells show median original-scale R??, correlation, passing/valid tests, and scenario coverage",
    caption="Pass requires R??>0, r>0.30, |bias|???0.05, ???20 observations and ???3 studies. Black borders indicate adequate scenario coverage."
  )
p_cs
ggsave(
  filename=file.path(FIG_DIR,"Figure_main_Cs_biome_transfer_heatmap.png"),
  plot=p_cs,width=16,height=9,units="in",dpi=PAPER_DPI,bg="white"
)

p_ra <- make_component_figure("RA")+
  patchwork::plot_annotation(
    title="Rescaled-abundance transferability across biomes",
    subtitle="Cells show original-scale R??, correlation, and transfer pass status",
    caption="Pass requires R??>0, r>0.30, |bias|???0.05, ???20 observations and ???3 studies."
  )
ggsave(
  filename=file.path(FIG_DIR,"FigureS_RA_biome_transfer_heatmap.png"),
  plot=p_ra,width=16,height=9,units="in",dpi=PAPER_DPI,bg="white"
)

message("STEP 08B COMPLETE: populated Cs and RA biome-transfer figures written to ",FIG_DIR)
