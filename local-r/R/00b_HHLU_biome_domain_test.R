# ======================================================================
# PRE-STEP 01 — HHLU CLASS 1/2 SUPPORT BY RESOLVE BIOME
# ======================================================================
source(file.path("R", "00_config.R"))
source(file.path("R", "00_utils.R"))

required <- c("terra","sf","dplyr","tidyr","readr","ggplot2","scales")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop("Install: ", paste(missing, collapse=", "))

suppressPackageStartupMessages({
  library(terra); library(sf); library(dplyr); library(tidyr)
  library(readr); library(ggplot2); library(scales)
})

DATA_DIR <- file.path(DIRS$prestep, "data")
FIG_DIR <- file.path(DIRS$prestep, "figures")
dir.create(DATA_DIR, recursive=TRUE, showWarnings=FALSE)
dir.create(FIG_DIR, recursive=TRUE, showWarnings=FALSE)

set.seed(BIOME_TEST_SEED)

eco <- sf::read_sf(ECOREGIONS_FILE, quiet=TRUE)
biome_col <- first_existing(eco, c("BIOME_NAME","Biome","BIOME","biome"),
                            "RESOLVE biome")
eco <- eco |>
  mutate(biome = as.character(.data[[biome_col]])) |>
  filter(biome %in% ALL_PRESENT_BIOMES) |>
  st_transform(4326)

r <- terra::rast(discover_hhlu_class_file(BIOME_TEST_YEAR))

sample_one <- function(b) {
  
  message("[BIOME] ", b)
  
  g <- eco |>
    filter(biome == b) |>
    st_make_valid()
  
  if (!nrow(g)) {
    return(tibble())
  }
  
  # Project before random sampling so sf does not treat lon/lat as planar.
  g_sample <- st_transform(
    g,
    6933   # global equal-area projection
  )
  
  pts <- suppressWarnings(
    st_sample(
      g_sample,
      size = BIOME_TEST_N_POINTS,
      type = "random",
      exact = TRUE
    )
  )
  
  if (!length(pts)) {
    return(tibble())
  }
  
  # Back to raster CRS / lon-lat
  s <- st_as_sf(pts) |>
    st_transform(crs(r))
  
  xy <- st_coordinates(s)
  
  ex <- terra::extract(
    r,
    xy
  )
  
  # terra::extract(x, matrix) may return either:
  #   one column  = raster values only
  #   >1 columns = ID + raster value(s)
  if (ncol(ex) == 1L) {
    val <- ex[[1]]
  } else {
    val <- ex[[ncol(ex)]]
  }
  
  tibble(
    biome = b,
    longitude = xy[, 1],
    latitude = xy[, 2],
    hhlu_class = as.integer(val)
  )
}
samples <- bind_rows(lapply(ALL_PRESENT_BIOMES, sample_one))
write_csv_safe(samples, file.path(DATA_DIR, "00_random_points_HHLU_classes.csv"))

long <- samples |>
  filter(!is.na(hhlu_class)) |>
  count(biome, hhlu_class, name="n") |>
  group_by(biome) |>
  mutate(prop=n/sum(n)) |>
  ungroup()
write_csv_safe(long, file.path(DATA_DIR, "01_HHLU_class_composition_long.csv"))

summary <- samples |>
  group_by(biome) |>
  summarise(
    n_sampled=n(),
    n_valid=sum(!is.na(hhlu_class)),
    prop_class1=mean(hhlu_class == 1L, na.rm=TRUE),
    prop_class2=mean(hhlu_class == 2L, na.rm=TRUE),
    prop_class1_or_2=mean(hhlu_class %in% c(1L,2L), na.rm=TRUE),
    prop_other=mean(!hhlu_class %in% c(1L,2L), na.rm=TRUE),
    class1_share_among_primary_like={
      den=sum(hhlu_class %in% c(1L,2L), na.rm=TRUE)
      if(den==0) NA_real_ else sum(hhlu_class==1L,na.rm=TRUE)/den
    },
    class2_share_among_primary_like={
      den=sum(hhlu_class %in% c(1L,2L), na.rm=TRUE)
      if(den==0) NA_real_ else sum(hhlu_class==2L,na.rm=TRUE)/den
    },
    .groups="drop"
  ) |>
  arrange(desc(prop_class1_or_2))
write_csv_safe(summary, file.path(DATA_DIR, "02_HHLU_primary_support_by_biome.csv"))

p <- summary |>
  select(biome, prop_class1, prop_class2, prop_other) |>
  pivot_longer(-biome, names_to="class_group", values_to="proportion") |>
  ggplot(aes(x=reorder(biome, proportion, FUN=sum), y=proportion,
             fill=class_group)) +
  geom_col() +
  coord_flip() +
  scale_y_continuous(labels=percent) +
  labs(
    title=paste0("HHLU class support across RESOLVE biomes (",BIOME_TEST_YEAR,")"),
    subtitle="Class 1 and class 2 shown separately before selecting the global forest domain",
    x=NULL, y="Proportion of sampled HHLU pixels", fill=NULL
  ) +
  theme_bw(base_size=10) +
  theme(legend.position="bottom")
p

ggsave(file.path(FIG_DIR,"figure_HHLU_class1_class2_by_biome.png"),
       p,width=10,height=8,dpi=PLOT_DPI,bg="white")

message("\nInspect:\n", file.path(DATA_DIR,"02_HHLU_primary_support_by_biome.csv"),
        "\nThen edit RETAINED_BIOMES in 00_config.R before Step 01.")
