# STEP 10 ??? four core paper figures (CI-gradient and RA-contrast revision)
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(readr);library(ggplot2);library(patchwork);library(scales)})
FIG <- file.path(DIRS$step10,"figures"); DAT <- file.path(DIRS$step10,"data")
dir.create(FIG,recursive=TRUE,showWarnings=FALSE);dir.create(DAT,recursive=TRUE,showWarnings=FALSE)
dpi <- if(exists("PLOT_DPI")) PLOT_DPI else 400

# ================================================================
# FIGURE 1: reference availability and PREDICTS-reference turnover
# ================================================================

defs <- read_csv(
  file.path(
    DIRS$step04,
    "data",
    "01_target_definitions.csv"
  ),
  show_col_types = FALSE
)

membership <- read_csv(
  file.path(
    DIRS$step04,
    "data",
    "02_reference_membership.csv"
  ),
  show_col_types = FALSE
) |>
  mutate(
    target_id = as.character(target_id),
    source_scenario_id = as.character(source_scenario_id),
    pool_type = toupper(as.character(pool_type))
  )

study_quality <- read_csv(
  file.path(
    DIRS$step03,
    "data",
    "02_study_assemblage_quality.csv"
  ),
  show_col_types = FALSE
)

# ------------------------------------------------
# 1. Identify all eligible studies
# ------------------------------------------------

eligible_studies <- study_quality |>
  filter(
    toupper(as.character(eligible)) %in%
      c("TRUE", "T", "1", "YES", "ELIGIBLE")
  ) |>
  distinct(study_id)

n_eligible_studies <- n_distinct(
  eligible_studies$study_id
)

message(
  "Eligible studies: ",
  n_eligible_studies
)

# ------------------------------------------------
# 2. Retain PREDICTS and scenario-only pools
#
# Intersections are excluded because Figure 1 concerns
# the underlying primary-site classification scenarios.
# ------------------------------------------------

reference_membership <- membership |>
  mutate(
    scenario = case_when(
      target_id == "PREDICTS" ~ "PREDICTS",
      pool_type == "PREDICTS" ~ "PREDICTS",
      TRUE ~ source_scenario_id
    )
  ) |>
  filter(
    target_id == "PREDICTS" |
      pool_type %in% c(
        "PREDICTS",
        "SCENARIO_ONLY",
        "SCENARIO"
      )
  ) |>
  filter(
    !is.na(scenario),
    scenario != ""
  ) |>
  semi_join(
    eligible_studies,
    by = "study_id"
  ) |>
  distinct(
    scenario,
    study_id,
    site_id
  )

# Expected remote-sensing scenarios
remote_scenarios <- c(
  "HHLU_0km_NA_fwd0",
  "HHLU_0km_NA_fwd2",
  "HHLU_3km_50pct_fwd0",
  "HHLU_3km_50pct_fwd2",
  "HHLU_3km_90pct_fwd0",
  "HHLU_3km_90pct_fwd2"
)

scenario_order <- c(
  remote_scenarios,
  "PREDICTS"
)

missing_scenarios <- setdiff(
  scenario_order,
  unique(reference_membership$scenario)
)

if (length(missing_scenarios) > 0L) {
  stop(
    "Reference membership is missing the following scenarios: ",
    paste(missing_scenarios, collapse = ", ")
  )
}

# ------------------------------------------------
# 3. Count reference sites in every study???scenario
#
# crossing() ensures that studies with zero reference
# sites are represented explicitly.
# ------------------------------------------------

study_scenario_reference_counts <-
  tidyr::crossing(
    study_id = eligible_studies$study_id,
    scenario = scenario_order
  ) |>
  left_join(
    reference_membership |>
      count(
        study_id,
        scenario,
        name = "n_reference_sites"
      ),
    by = c(
      "study_id",
      "scenario"
    )
  ) |>
  mutate(
    n_reference_sites = replace_na(
      n_reference_sites,
      0L
    )
  )

cnt_corrected <-
  study_scenario_reference_counts |>
  group_by(scenario) |>
  summarise(
    n_eligible_studies =
      n_distinct(study_id),
    
    n_studies_with_reference =
      sum(n_reference_sites > 0),
    
    n_studies_without_reference =
      sum(n_reference_sites == 0),
    
    n_primary_minimal_sites =
      sum(n_reference_sites),
    
    .groups = "drop"
  ) |>
  mutate(
    scenario = factor(
      scenario,
      levels = scenario_order
    )
  ) |>
  arrange(scenario)

print(
  cnt_corrected,
  n = Inf
)

# Validation: every scenario must account for all eligible studies
stopifnot(
  all(
    cnt_corrected$n_studies_with_reference +
      cnt_corrected$n_studies_without_reference ==
      cnt_corrected$n_eligible_studies
  )
)

write_csv_safe(
  cnt_corrected,
  file.path(
    DAT,
    "scenario_study_reference_counts_corrected.csv"
  )
)

write_csv_safe(
  study_scenario_reference_counts,
  file.path(
    DAT,
    "study_scenario_reference_counts_corrected.csv"
  )
)

# ------------------------------------------------
# 4. Recompute PREDICTS-site retention
# ------------------------------------------------

predicts_membership <-
  reference_membership |>
  filter(scenario == "PREDICTS") |>
  select(
    study_id,
    site_id
  ) |>
  distinct()

predicts_counts <-
  predicts_membership |>
  count(
    study_id,
    name = "n_predicts"
  )

# All studies for which retention can be evaluated:
# studies containing at least one PREDICTS reference site.
predicts_studies <- predicts_counts |>
  distinct(study_id)

scenario_membership <-
  reference_membership |>
  filter(
    scenario %in% remote_scenarios
  ) |>
  select(
    scenario,
    study_id,
    site_id
  ) |>
  distinct()

scenario_counts <-
  scenario_membership |>
  count(
    scenario,
    study_id,
    name = "n_scenario"
  )

shared_counts <-
  scenario_membership |>
  inner_join(
    predicts_membership,
    by = c(
      "study_id",
      "site_id"
    )
  ) |>
  count(
    scenario,
    study_id,
    name = "n_shared"
  )

# Complete all combinations of:
# remote scenario ?? study containing a PREDICTS reference.
#
# This retains studies with zero remote reference sites
# and studies with zero shared sites.
ov_corrected <-
  tidyr::crossing(
    scenario = remote_scenarios,
    study_id = predicts_studies$study_id
  ) |>
  left_join(
    predicts_counts,
    by = "study_id"
  ) |>
  left_join(
    scenario_counts,
    by = c(
      "scenario",
      "study_id"
    )
  ) |>
  left_join(
    shared_counts,
    by = c(
      "scenario",
      "study_id"
    )
  ) |>
  mutate(
    n_scenario = replace_na(
      n_scenario,
      0L
    ),
    
    n_shared = replace_na(
      n_shared,
      0L
    ),
    
    overlap_pct = 100 *
      n_shared /
      n_predicts,
    
    scenario = factor(
      scenario,
      levels = remote_scenarios
    )
  ) |>
  arrange(
    scenario,
    study_id
  )

overlap_audit <-
  ov_corrected |>
  group_by(scenario) |>
  summarise(
    n_predicts_studies =
      n_distinct(study_id),
    
    n_with_scenario_reference =
      sum(n_scenario > 0),
    
    n_without_scenario_reference =
      sum(n_scenario == 0),
    
    n_with_zero_overlap =
      sum(n_shared == 0),
    
    median_overlap_pct =
      median(
        overlap_pct,
        na.rm = TRUE
      ),
    
    mean_overlap_pct =
      mean(
        overlap_pct,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

print(
  overlap_audit,
  n = Inf
)

write_csv_safe(
  ov_corrected,
  file.path(
    DAT,
    "scenario_primary_overlap_by_study_corrected.csv"
  )
)

write_csv_safe(
  overlap_audit,
  file.path(
    DAT,
    "scenario_primary_overlap_audit.csv"
  )
)

# ------------------------------------------------
# 5. Short scenario labels
# ------------------------------------------------

scenario_labels <- c(
  "HHLU_0km_NA_fwd0" = "A",
  "HHLU_0km_NA_fwd2" = "A1",
  "HHLU_3km_50pct_fwd0" = "B",
  "HHLU_3km_50pct_fwd2" = "B1",
  "HHLU_3km_90pct_fwd0" = "C",
  "HHLU_3km_90pct_fwd2" = "C1",
  "PREDICTS" = "P"
)

# ------------------------------------------------
# 6. Panel A: studies retaining ???1 reference site
#             and total number of reference sites
# ------------------------------------------------

scale_factor <-
  max(
    cnt_corrected$n_studies_with_reference,
    na.rm = TRUE
  ) /
  max(
    cnt_corrected$n_primary_minimal_sites,
    na.rm = TRUE
  )

# ------------------------------------------------
# Panel A axis limits
# ------------------------------------------------

study_axis_max <- ceiling(
  max(
    cnt_corrected$n_studies_with_reference,
    na.rm = TRUE
  ) / 50
) * 50

# ------------------------------------------------
# Panel A: studies retaining ???1 reference site
#          and total number of reference sites
# ------------------------------------------------

p1a <-
  ggplot(
    p1a_data,
    aes(
      x = scenario,
      y = plot_value,
      fill = measure
    )
  ) +
  geom_col(
    position = position_dodge(width = 0.9),
    width = 0.8
  ) +
  scale_x_discrete(
    labels = scenario_labels,
    drop = FALSE
  ) +
  scale_y_continuous(
    name = "Studies with ???1 primary-minimal site",
    limits = c(0, study_axis_max),
    breaks = seq(
      0,
      study_axis_max,
      by = 50
    ),
    expand = expansion(
      mult = c(0, 0.02)
    ),
    sec.axis = sec_axis(
      ~ . / scale_factor,
      name = "Number of primary-minimal sites"
    )
  ) +
  scale_fill_manual(
    values = c(
      "Studies with ???1 reference site" = "#173BCE",
      "Primary-minimal sites" = "#D7191C"
    )
  ) +
  labs(
    x = "Reference scenario",
    fill = NULL,
    tag = "A"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5
    ),
    legend.position = "bottom"
  )

# ------------------------------------------------
# Panel B: percentage of PREDICTS reference sites
# retained by each remote-sensing scenario
# ------------------------------------------------

p1b <-
  ggplot(
    ov_corrected,
    aes(
      x = scenario,
      y = overlap_pct
    )
  ) +
  geom_boxplot(
    outlier.alpha = 0.35,
    width = 0.65
  ) +
  scale_x_discrete(
    labels = scenario_labels[remote_scenarios],
    drop = FALSE
  ) +
  scale_y_continuous(
    name = "PREDICTS primary-minimal sites retained (%)",
    breaks = seq(
      0,
      100,
      by = 25
    ),
    expand = expansion(
      mult = c(0, 0.02)
    )
  ) +
  coord_cartesian(
    ylim = c(0, 100)
  ) +
  labs(
    x = "Remote-sensing reference scenario",
    tag = "B",
    caption = paste0(
      "Calculated for the ",
      n_distinct(predicts_membership$study_id),
      " studies containing ???1 PREDICTS reference site."
    )
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5
    )
  )

# ------------------------------------------------
# Combine and export Figure 1
# ------------------------------------------------

g1 <-
  p1a +
  p1b +
  plot_layout(
    widths = c(1.15, 1),
    guides = "collect"
  ) &
  theme(
    legend.position = "bottom"
  )

g1

ggsave(
  filename = file.path(
    FIG,
    "Figure1_scenario_support_overlap_corrected.png"
  ),
  plot = g1,
  width = 14,
  height = 6,
  units = "in",
  dpi = dpi,
  bg = "white"
)

# Figure 2: observed delta BII by PREDICTS LULC
# and reference scenario

# Figure 2: observed delta BII by PREDICTS LULC and reference scenario
targ <- read_csv(file.path(DIRS$step04,"data","bii_PRIMARY_reference_pools_raw.csv"),show_col_types=FALSE)
pred <- read_csv(file.path(DIRS$step05,"data","site_predictors.csv"),show_col_types=FALSE) |> filter(observation_year>=2001)
targ <- targ |> semi_join(pred,by=c("site_id","study_id"))
lulc <- intersect(c("Predominant_land_use","Land_use","PREDICTS_LULC","land_use"),names(targ))[[1]]
bii <- targ |> mutate(BII=RA_raw*Cs_unweighted_raw,LULC=as.character(.data[[lulc]]))
base <- bii |> filter(target_id=="PREDICTS") |> group_by(LULC) |> summarise(BII_PREDICTS=mean(BII,na.rm=TRUE),.groups="drop")
delta <- bii |> group_by(target_id,LULC) |> summarise(BII=mean(BII,na.rm=TRUE),n=n(),.groups="drop") |>
  left_join(base,by="LULC") |> mutate(delta_BII=BII-BII_PREDICTS)
write_csv_safe(delta,file.path(DAT,"delta_BII_by_LULC_scenario.csv"))
p2 <- ggplot(delta,aes(target_id,LULC,fill=delta_BII))+geom_tile(color="white",linewidth=.15)+
  geom_text(aes(label=sprintf("%.2f",delta_BII)),size=2.6)+scale_fill_gradient2(midpoint=0)+
  labs(x="Reference scenario",y="PREDICTS land use",fill=expression(Delta*BII))+
  theme_bw()+theme(axis.text.x=element_text(angle=55,hjust=1))
p2
ggsave(filename=file.path(FIG,"Figure2_delta_BII_heatmap.png"),plot=p2,
       width=12,height=8,units="in",dpi=dpi,bg="white")

# Figures 3 and 4: baseline coefficients.
co <- read_csv(file.path(DIRS$step07,"baseline_coefficients.csv"),show_col_types=FALSE) |>
  mutate(star=ifelse(!is.na(p.value)&p.value<.05,"*",""),label=paste0(sprintf("%.2f",estimate),star))

# --------------------------------------------------------------------
# Figure 3: each tile is a left-to-right gradient from CI low to CI high.
# All tiles use the same global red-white-blue scale and zero midpoint.
# --------------------------------------------------------------------
model_order <- c("HHLU_HII","HHLU_ONLY","HII_ONLY")
predictor_order <- c("HII_z","HHLU_urbn","HHLU_secd","HHLU_prim",
                     "HHLU_past","HHLU_crop","HHLU_agro")
cs <- co |> filter(response=="Cs",term!="(Intercept)",
                   is.finite(estimate),is.finite(conf.low),is.finite(conf.high)) |>
  mutate(model_config=factor(model_config,levels=model_order),
         target_id=factor(target_id,levels=unique(target_id)),
         x_id=as.integer(target_id),row_key=paste(model_config,term,sep="__"))
row_levels <- unlist(lapply(model_order,function(mm)
  paste(mm,predictor_order[predictor_order %in% cs$term[cs$model_config==mm]],sep="__")))
cs <- cs |> mutate(y_id=match(row_key,row_levels))
row_labs <- setNames(sub("^.*__","",row_levels),seq_along(row_levels))
scenario_labs <- levels(cs$target_id)
ci_limits <- range(c(cs$conf.low,cs$conf.high),finite=TRUE)
n_stripes <- 80L
cs_gradient <- cs |> tidyr::uncount(n_stripes,.id="stripe") |>
  mutate(xmin=x_id-.5+(stripe-1)/n_stripes,xmax=x_id-.5+stripe/n_stripes,
         ymin=y_id-.46,ymax=y_id+.46,
         gradient_value=conf.low+((stripe-.5)/n_stripes)*(conf.high-conf.low))
p3 <- ggplot()+
  geom_rect(data=cs_gradient,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,
                                 fill=gradient_value),colour=NA)+
  geom_rect(data=cs,aes(xmin=x_id-.5,xmax=x_id+.5,ymin=y_id-.46,ymax=y_id+.46),
            fill=NA,colour="white",linewidth=.2)+
  geom_text(data=cs,aes(x=x_id,y=y_id,label=label),size=2.55)+
  facet_grid(model_config~.,scales="free_y",space="free_y",drop=TRUE)+
  scale_x_continuous(breaks=seq_along(scenario_labs),labels=scenario_labs,
                     expand=expansion(mult=c(.003,.003)))+
  scale_y_continuous(breaks=seq_along(row_levels),labels=row_labs,
                     expand=expansion(mult=c(.02,.02)))+
  scale_fill_gradient2(low="#9E2A2B",mid="white",high="#2166AC",midpoint=0,
                       limits=ci_limits,oob=scales::squish,name="95% CI value")+
  labs(x="Reference scenario",y=NULL,
       caption="Each tile runs from the lower 95% CI (left) to the upper 95% CI (right). * p < 0.05")+
  theme_bw()+theme(axis.text.x=element_text(angle=55,hjust=1),
                   panel.spacing.y=grid::unit(1,"lines"),strip.text.y=element_text(face="bold"))
p3
ggsave(filename=file.path(FIG,"Figure3_Cs_coefficients_CI_gradient.png"),plot=p3,
       width=15,height=10,units="in",dpi=dpi,bg="white")

# --------------------------------------------------------------------
# Figure 4: HHLU effects are contrasts against primary vegetation.
# Contrast SEs use the full fixed-effect covariance matrix. HII remains a slope.
# --------------------------------------------------------------------
mods <- readRDS(file.path(DIRS$step07,"baseline_models.rds"))
perf <- read_csv(file.path(DIRS$step07,"baseline_model_performance.csv"),show_col_types=FALSE)
contrast_one <- function(mod,config) {
  if(is.null(mod)) return(tibble())
  b <- lme4::fixef(mod); V <- as.matrix(vcov(mod)); nms <- names(b)
  prim <- grep("^HHLU_(prim|primary)$",nms,value=TRUE)
  out <- tibble()
  if(length(prim)==1L) {
    others <- setdiff(grep("^HHLU_",nms,value=TRUE),prim)
    out <- bind_rows(lapply(others,function(tt) {
      est <- unname(b[tt]-b[prim])
      se <- sqrt(V[tt,tt]+V[prim,prim]-2*V[tt,prim])
      z <- est/se
      tibble(model_config=config,predictor=tt,comparison=paste0(tt," - ",prim),
             estimate=est,std.error=se,conf.low=est-1.96*se,conf.high=est+1.96*se,
             p.value=2*pnorm(abs(z),lower.tail=FALSE))
    }))
  }
  if("HII_z" %in% nms) {
    se <- sqrt(V["HII_z","HII_z"]); est <- unname(b["HII_z"]); z <- est/se
    out <- bind_rows(out,tibble(model_config=config,predictor="HII_z",comparison="HII slope",
                                estimate=est,std.error=se,conf.low=est-1.96*se,conf.high=est+1.96*se,
                                p.value=2*pnorm(abs(z),lower.tail=FALSE)))
  }
  out
}
ra_rows <- which(perf$response=="RA" & perf$target_id=="RA_INVARIANT")
ra_contrasts <- bind_rows(lapply(ra_rows,function(i)
  contrast_one(mods[[i]],as.character(perf$model_config[i])))) |>
  mutate(star=ifelse(is.finite(p.value)&p.value<.05,"*",""),
         predictor=sub("^HHLU_","",predictor),
         label=paste(model_config,predictor,sep=" | "))
label_order <- c(paste("HHLU_ONLY",c("agro","crop","past","secd","urbn"),sep=" | "),
                 "HII_ONLY | HII_z",
                 paste("HHLU_HII",c("agro","crop","past","secd","urbn","HII_z"),sep=" | "))
ra_contrasts <- ra_contrasts |> mutate(label=factor(label,levels=label_order))
write_csv_safe(ra_contrasts,file.path(DAT,"RA_contrasts_against_primary.csv"))
p4 <- ggplot(ra_contrasts,aes(label,estimate,color=model_config))+
  geom_hline(yintercept=0,linetype=2)+
  geom_errorbar(aes(ymin=conf.low,ymax=conf.high),width=.18)+geom_point(size=2.4)+
  geom_text(aes(label=star),nudge_x=.2,nudge_y=.003,show.legend=FALSE)+
  labs(x=NULL,y="Effect on RA (HHLU class minus primary vegetation)",color="Model",
       caption="HII is shown as its standardized slope. Error bars are 95% confidence intervals. * p < 0.05")+
  theme_bw()+theme(axis.text.x=element_text(angle=60,hjust=1))
p4
ggsave(filename=file.path(FIG,"Figure4_RA_contrasts_primary.png"),plot=p4,
       width=13,height=7,units="in",dpi=dpi,bg="white")



#####unique data
library(dplyr)
library(readr)

# All observations used under at least one reference scenario
targets <- read_csv(
  file.path(
    DIRS$step04, "data",
    "bii_PRIMARY_reference_pools_raw.csv"
  ),
  show_col_types = FALSE
)

# Coordinates, study identity and observation year
site_info <- read_csv(
  file.path(DIRS$step05, "data", "site_predictors.csv"),
  show_col_types = FALSE
)

# Union of all sites occurring in any classification scenario
points_used <- targets |>
  distinct(study_id, site_id) |>
  inner_join(
    site_info |>
      select(
        study_id,
        site_id,
        latitude,
        longitude,
        observation_year
      ),
    by = c("study_id", "site_id")
  ) |>
  filter(
    !is.na(latitude),
    !is.na(longitude),
    !is.na(observation_year)
  ) |>
  distinct(
    latitude,
    longitude,
    observation_year,
    .keep_all = TRUE
  ) |>
  arrange(study_id, observation_year, site_id)

write_csv(
  points_used,
  file.path(DIRS$step10, "data", "unique_points_used_all_scenarios.csv")
)

nrow(points_used)

points_used |>
  select(latitude, longitude, observation_year) |>
  write_csv(
    file.path(
      DIRS$step10, "data",
      "unique_lat_lon_year_all_scenarios.csv"
    )
  )
