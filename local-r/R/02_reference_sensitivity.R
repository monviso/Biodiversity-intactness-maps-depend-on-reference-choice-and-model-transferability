# ======================================================================
# STEP 02 — REFERENCE MEMBERSHIP / SUPPORT SENSITIVITY
# ======================================================================
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
})

IN <- file.path(DIRS$step01,"data","reference_site_membership_long.rds")
DATA_DIR <- file.path(DIRS$step02,"data")
FIG_DIR <- file.path(DIRS$step02,"figures")
dir.create(DATA_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(FIG_DIR,recursive=TRUE,showWarnings=FALSE)

m <- readRDS(IN)

summary <- m |>
  group_by(scenario_id,product,buffer_km,threshold,forward_years) |>
  summarise(
    n_evaluable_sites=n_distinct(site_id[available %in% TRUE]),
    n_evaluable_studies=n_distinct(study_id[available %in% TRUE]),
    n_reference_sites=n_distinct(site_id[available %in% TRUE & primary %in% TRUE]),
    n_reference_studies=n_distinct(study_id[available %in% TRUE & primary %in% TRUE]),
    new_vs_predicts=n_distinct(site_id[
      available %in% TRUE & primary %in% TRUE & predicts_primary %in% FALSE
    ]),
    lost_predicts=n_distinct(site_id[
      available %in% TRUE & primary %in% FALSE & predicts_primary %in% TRUE
    ]),
    .groups="drop"
  )
write_csv_safe(summary,file.path(DATA_DIR,"01_reference_scenario_summary.csv"))

by_biome <- m |>
  filter(available %in% TRUE,primary %in% TRUE) |>
  count(scenario_id,biome,study_id,name="n_sites") |>
  group_by(scenario_id,biome) |>
  summarise(n_sites=sum(n_sites),n_studies=n_distinct(study_id),.groups="drop")
write_csv_safe(by_biome,file.path(DATA_DIR,"02_reference_support_by_biome.csv"))

by_kingdom <- m |>
  filter(available %in% TRUE,primary %in% TRUE) |>
  count(scenario_id,Kingdom,study_id,name="n_sites") |>
  group_by(scenario_id,Kingdom) |>
  summarise(n_sites=sum(n_sites),n_studies=n_distinct(study_id),.groups="drop")
write_csv_safe(by_kingdom,file.path(DATA_DIR,"03_reference_support_by_kingdom.csv"))

predset <- m |> filter(scenario_id=="PREDICTS",available,primary) |>
  select(site_id,pred=primary)
rs <- m |> filter(scenario_id!="PREDICTS",available) |>
  select(scenario_id,site_id,rs=primary) |>
  left_join(predset,by="site_id") |>
  mutate(pred=coalesce(pred,FALSE))

agreement <- rs |>
  group_by(scenario_id) |>
  summarise(
    n_compared=n(),
    shared=sum(pred & rs),
    predicts_only=sum(pred & !rs),
    hhlu_only=sum(!pred & rs),
    neither=sum(!pred & !rs),
    jaccard=shared/(shared+predicts_only+hhlu_only),
    .groups="drop"
  )
write_csv_safe(agreement,file.path(DATA_DIR,"04_agreement_with_PREDICTS.csv"))

p <- by_biome |>
  ggplot(aes(x=scenario_id,y=reorder(biome,n_sites),fill=n_studies)) +
  geom_tile() +
  labs(title="Reference-study support by HHLU definition and biome",
       x=NULL,y=NULL,fill="Studies") +
  theme_bw(base_size=9) +
  theme(axis.text.x=element_text(angle=60,hjust=1))
p

ggsave(file.path(FIG_DIR,"figure_reference_studies_by_biome.png"),
       p,width=12,height=7,dpi=PLOT_DPI,bg="white")

p <- by_kingdom |>
  ggplot(aes(x=scenario_id,y=reorder(Kingdom,n_sites),fill=n_studies)) +
  geom_tile() +
  labs(title="Reference-study support by HHLU definition and Kingdome",
       x=NULL,y=NULL,fill="Studies") +
  theme_bw(base_size=9) +
  theme(axis.text.x=element_text(angle=60,hjust=1))
p

ggsave(file.path(FIG_DIR,"figure_reference_studies_by_kingdome.png"),
       p,width=12,height=7,dpi=PLOT_DPI,bg="white")
