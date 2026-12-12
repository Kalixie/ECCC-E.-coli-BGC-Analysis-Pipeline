# V10. Nadira Robertson

# 0. Setup ----

# Load Libraries

library(tidyverse)
library(readxl)

# Plot colours

cat_cols <- c(
  "#2a78d6", "#1baf7a", "#eb7834", "#eda100",
  "#e87ba4", "#008300", "#6250d6", "#e34948"
)

other_col <- "#c9c8c2"

# KnownClusterBlast similarity colours

conf_cols <- c(
  "High (>=75%)" = "#104281",
  "Medium (50-74%)" = "#2a78d6",
  "Low (15-49%)" = "#86b6ef",
  "Below 15%" = other_col
)

# Known compounds

key_compounds <- c(
  "Enterobactin", "Aerobactin", "Yersiniabactin", "Colibactin",
  "Aryl polyenes", "Microcins"
)
compound_cols <- c(setNames(cat_cols[1:6], key_compounds), "Other" = other_col)

# Set consistent plot theme

theme_set(theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title.position = "plot"
  ))

# Save a figure as PNG and PDF

fig_dir <- "C:/Users/arlna/Documents/6999_Summer_Project/figures/"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

save_fig <- function(plot, name, width = 7, height = 5) {
  ggsave(paste0(fig_dir, name, ".png"), plot, width = width, height = height, dpi = 300, bg = "white")
  ggsave(paste0(fig_dir, name, ".pdf"), plot, width = width, height = height)
}

# 1. antiSMASH ----

## 1.1 Antismash EXTRACTION FUNCTIONS ----

get_region_block <- function(lines) {
  start <- which(str_detect(lines, "^ {5}region\\s"))
  if (length(start) == 0) {
    return(character(0))
  }
  start <- start[1]
  nxt <- which((str_detect(lines, "^ {5}\\S") | str_detect(lines, "^ORIGIN")) &
    seq_along(lines) > start)
  end <- if (length(nxt) > 0) nxt[1] - 1 else length(lines)
  lines[start:end]
}

# Extract BGC type, start/end coordinates and contig edge from an antiSMASH GBK file

read_region_gbk <- function(filepath) {
  lines <- readLines(filepath, warn = FALSE)
  block <- get_region_block(lines)
  products <- unique(na.omit(str_extract(block, '(?<=/product=")[^"]+')))
  edge <- block[str_detect(block, "/contig_edge=")]
  tibble(
    bgc_type       = if (length(products) > 0) paste(sort(products), collapse = "+") else "unknown",
    bgc_start      = as.numeric(str_extract(lines[str_detect(lines, "Orig\\. start")][1], "\\d+")),
    bgc_end        = as.numeric(str_extract(lines[str_detect(lines, "Orig\\. end")][1], "\\d+")),
    on_contig_edge = if (length(edge) > 0) str_detect(edge[1], '"True"') else NA
  )
}

## 1.2 Load antiSMASH Files & Build Table ----

bgc_files <- list.files(
  "C:/Users/arlna/Documents/6999_Summer_Project/for_R/all_region_gbks/",
  pattern = "region.*\\.gbk$",
  recursive = FALSE,
  full.names = TRUE
)

cat("BGC region file count:", length(bgc_files), "\n")

# Build Metadata Table

bgc_table <- tibble(filepath = bgc_files) %>%
  mutate(
    filename    = basename(filepath),
    sample      = str_remove(filename, "_NODE.*$"),
    contig_base = str_remove(filename, "\\.region\\d+\\.gbk$"),
    region_num  = as.integer(str_extract(filename, "(?<=\\.region)\\d+")),
    gbk         = map(filepath, read_region_gbk)
  ) %>%
  unnest(gbk) %>%
  mutate(
    products = str_split(bgc_type, "\\+"),
    bgc_size = bgc_end - bgc_start
  )

## 1.3 KnownClusterBlast results (from antiSMASH JSON) ----

kcb_hits <- read_tsv("C:/Users/arlna/Documents/6999_Summer_Project/for_R/kcb_similarity.tsv",
  show_col_types = FALSE
) %>%
  transmute(
    contig_base = paste0(sample_folder, "_", record_id),
    region_num,
    mibig_id,
    compound = description,
    kcb_similarity = similarity
  ) %>%
  arrange(desc(kcb_similarity)) %>%
  distinct(contig_base, region_num, .keep_all = TRUE)

# antiSMASH 8 confidence levels:

bgc_table <- bgc_table %>%
  left_join(kcb_hits, by = c("contig_base", "region_num")) %>%
  mutate(
    match_level = case_when(
      is.na(kcb_similarity) ~ "No MIBiG match",
      kcb_similarity >= 75 ~ "Close match",
      kcb_similarity >= 15 ~ "Distant match",
      TRUE ~ "No close MIBiG match"
    ),
    kcb_confidence = case_when(
      is.na(kcb_similarity) ~ NA_character_,
      kcb_similarity >= 75 ~ "High (>=75%)",
      kcb_similarity >= 50 ~ "Medium (50-74%)",
      kcb_similarity >= 15 ~ "Low (15-49%)",
      TRUE ~ "Below 15%"
    ),
    kcb_confidence = factor(kcb_confidence, levels = names(conf_cols)),
    compound_conf = if_else(match_level %in% c("Close match", "Distant match"),
      compound, NA_character_
    ),
    novel_candidate = match_level %in% c("No MIBiG match", "No close MIBiG match")
  )

bgc_table %>% count(match_level)

## 1.4 BGC class with terpene-precursor removed ----

bgc_table <- bgc_table %>%
  mutate(bgc_class = map_chr(products, ~ paste(setdiff(.x, "terpene-precursor"), collapse = "+")))

## 1.5 Convert SRR / GCA / GCF names to Isolate IDs ----

meta_dir <- "C:/Users/arlna/Documents/6999_Summer_Project/for_R/October/"

# File 1: humansupp.xlsx (SRR -> ID and GCA/GCF -> ID)

humansupp <- read_excel(paste0(meta_dir, "humansupp.xlsx"))

map_supp_srr <- humansupp %>%
  select(acc = `SRA accession no.`, isolate_id = `Isolate identifier from this study`) %>%
  separate_rows(acc, sep = "[,;\\s]+") %>%
  mutate(source = "humansupp (SRR)")

map_supp_gc <- humansupp %>%
  select(acc = `WGS accession no.c`, isolate_id = `Isolate identifier from this study`) %>%
  separate_rows(acc, sep = "[,;\\s]+") %>%
  mutate(source = "humansupp (GCA/GCF)")

# File 2: human_csnip_metadata.csv (SRR -> ID)

csnip <- read_csv(paste0(meta_dir, "human_csnip_metadata.csv"), show_col_types = FALSE)

map_csnip <- csnip %>%
  select(acc = srr_run, isolate_id = nmlpid) %>%
  mutate(
    acc = as.character(acc), isolate_id = as.character(isolate_id),
    source = "csnip (SRR)"
  )

# Make an accession comparable, remove version numbers and GCF_ written as GCA_ so they match either way

clean_acc <- function(x) {
  x %>%
    str_trim() %>%
    str_remove("\\.\\d+$") %>%
    str_replace("^GCF_", "GCA_")
}

# Combined look-up

id_map <- bind_rows(map_supp_srr, map_supp_gc, map_csnip) %>%
  mutate(
    acc = clean_acc(acc),
    isolate_id = str_trim(as.character(isolate_id))
  ) %>%
  filter(!is.na(acc), acc != "", !is.na(isolate_id)) %>%
  distinct(acc, isolate_id, .keep_all = TRUE)

# GCA/GCF genomes may not have NODE contigs, so pull the accession directly

bgc_table <- bgc_table %>%
  mutate(
    sample = str_remove(filename, "_NODE.*$"),
    sample_orig = case_when(
      str_detect(filename, "^GC[AF]_") ~ str_extract(filename, "^GC[AF]_\\d+"),
      TRUE ~ sample
    )
  )

# Convert

bgc_table <- bgc_table %>%
  mutate(lookup_key = clean_acc(sample_orig)) %>%
  left_join(id_map %>% select(acc, isolate_id, source), by = c("lookup_key" = "acc")) %>%
  mutate(sample = coalesce(isolate_id, sample_orig))

# Conversion report

conv <- bgc_table %>% distinct(sample_orig, sample, source)

needs_conv <- conv %>% filter(str_detect(sample_orig, "^([SED]RR|GC[AF]_)"))

cat("\nSamples needing conversion:", nrow(needs_conv), "\n")
cat("Converted:", sum(!is.na(needs_conv$source)), "\n")
cat("Not converted:", sum(is.na(needs_conv$source)), "\n\n")

# 133 remaining as SRR with no metadata/no matching isolate ID

needs_conv %>% count(source)
needs_conv %>%
  filter(is.na(source)) %>%
  pull(sample_orig)

## 1.6 Metadata, collection year and exclusions ----

for_R <- "C:/Users/arlna/Documents/6999_Summer_Project/for_R/"

# Gets year, only starting with 19 or 20

get_year <- function(x) as.numeric(str_extract(as.character(x), "(?<!\\d)(19|20)\\d{2}(?!\\d)"))

# Every isolate in the data, under both its isolate ID and its original file name

our_ids <- bgc_table %>% distinct(sample, sample_orig)
all_keys <- bind_rows(
  our_ids %>% transmute(key = sample, sample),
  our_ids %>% transmute(key = sample_orig, sample)
) %>%
  distinct()

samples_before_cut <- unique(our_ids$sample)

## Load metadata ----

meta_main <- read_excel(paste0(for_R, "Supplementary_Table_S1_Metadata_5468_updated (1).xlsx")) %>%
  mutate(
    `Isolate ID` = as.character(`Isolate ID`),
    `MLST ST` = as.character(`MLST ST`)
  )
supp_old <- read_excel("C:/Users/arlna/Documents/6999_Summer_Project/supp_table.xlsx")

sra_table <- read_csv(paste0(for_R, "SraRunTable.csv"), show_col_types = FALSE)

# Isolates not in the main metadata, recover their Sector and MLST ST from the old supp_table

not_in_main <- all_keys %>% filter(!sample %in% meta_main$`Isolate ID`)

old_extra <- supp_old %>%
  transmute(key = as.character(`Isolate ID`), Sector, `MLST ST` = as.character(`MLST ST`)) %>%
  inner_join(not_in_main, by = "key") %>%
  distinct(sample, .keep_all = TRUE) %>%
  transmute(`Isolate ID` = sample, Sector, `MLST ST`)

metadata <- bind_rows(meta_main, old_extra) %>%
  distinct(`Isolate ID`, .keep_all = TRUE)

## Collection years----

year_sources <- bind_rows(
  meta_main %>% transmute(
    key = `Isolate ID`, year = get_year(Year),
    source = "1 S1 metadata (updated)"
  ),
  csnip %>% transmute(
    key = as.character(nmlpid), year = get_year(year),
    source = "2 CSNIP"
  ),
  csnip %>% transmute(
    key = as.character(srr_run), year = get_year(year),
    source = "2 CSNIP"
  ),
  sra_table %>% transmute(
    key = as.character(Run), year = get_year(Collection_Date),
    source = "3 NCBI BioSample (SraRunTable)"
  )
) %>%
  filter(!is.na(key), !is.na(year)) %>%
  inner_join(all_keys, by = "key", relationship = "many-to-many")

isolate_years <- year_sources %>%
  arrange(sample, source) %>%
  distinct(sample, .keep_all = TRUE) %>%
  select(sample, year_final = year, year_source = source)

# Where did each isolate's year come from

isolate_years %>% count(year_source)

# Put the final year into the metadata

metadata <- metadata %>%
  left_join(isolate_years %>% select(`Isolate ID` = sample, year_final), by = "Isolate ID") %>%
  mutate(Year = year_final) %>%
  select(-year_final)

## Exclusions ----

isolate_status <- tibble(sample = samples_before_cut) %>%
  left_join(metadata %>% distinct(sample = `Isolate ID`, Sector, Year), by = "sample") %>%
  mutate(reason = case_when(
    is.na(Sector) ~ "Excluded: no metadata",
    is.na(Year) ~ "Excluded: no collection year",
    Year < 2010 ~ "Excluded: collected before 2010",
    TRUE ~ "Kept"
  ))

# Summary: how many isolates per sector for each reason

isolate_status %>%
  count(Sector, reason) %>%
  pivot_wider(names_from = reason, values_from = n, values_fill = 0)

# Exclusions

exclude_ids <- isolate_status %>%
  filter(reason != "Kept") %>%
  pull(sample)

bgc_table <- bgc_table %>% filter(!sample %in% exclude_ids)


## Build mega and check ----

mega <- bgc_table %>% left_join(metadata, by = c("sample" = "Isolate ID"))

# One row per isolate in final

final <- mega %>% distinct(sample, Sector, Year)

# Final Check

sum(is.na(final$Sector))
sum(is.na(final$Year))
sum(final$Year < 2010, na.rm = TRUE)
sum(duplicated(final$sample))
mega %>%
  distinct(sample, sample_orig) %>%
  count(sample) %>%
  filter(n > 1) %>%
  nrow()

# Final isolates per sector

final %>% count(Sector)

# Sector colours using final

sector_levels <- sort(unique(final$Sector))
sector_cols <- setNames(cat_cols[seq_along(sector_levels)], sector_levels)

# BGC count per isolate (terpene-precursor excluded)

bgc_per_isolate <- final %>%
  left_join(mega %>% filter(bgc_type != "terpene-precursor") %>% count(sample, name = "bgc_count"),
    by = "sample"
  ) %>%
  mutate(bgc_count = replace_na(bgc_count, 0L))

# % of regions on a contig edge

mega %>%
  filter(bgc_type != "terpene-precursor") %>%
  group_by(Sector) %>%
  summarise(regions = n(), pct_on_edge = round(mean(on_contig_edge, na.rm = TRUE) * 100, 1))

# BGC classes carried by each isolate, hybrid regions count under each of their classes

iso_class <- mega %>%
  select(sample, Sector, products) %>%
  unnest_longer(products) %>%
  filter(products != "terpene-precursor") %>%
  distinct(sample, Sector, products)

## 1.7 mlst results ----

# STs from mlst (Achtman scheme) run on all 5,478 assemblies

mlst_new <- read_csv(paste0(for_R, "mlst_clean.csv"), col_names = FALSE, show_col_types = FALSE) %>%
  transmute(
    stem = str_remove(basename(X1), "\\.fa$"),
    ST = na_if(as.character(X3), "-")
  ) %>%
  mutate(sample_orig = if_else(str_detect(stem, "^GC[AF]_"),
    str_extract(stem, "^GC[AF]_\\d+"), stem
  )) %>%
  distinct(sample_orig, .keep_all = TRUE)

# Replace the metadata ST everywhere downstream

mega <- mega %>%
  select(-`MLST ST`) %>%
  left_join(mlst_new %>% select(sample_orig, `MLST ST` = ST), by = "sample_orig")

mlst <- mega %>% distinct(sample, ST = `MLST ST`)

## 1.8 Mobsuite ----

mob_dir <- "C:/Users/arlna/Documents/6999_Summer_Project/for_R/mobsuite_final/"

# Read every file with this name from all sample folders

read_mob <- function(file_name) {
  files <- list.files(mob_dir, pattern = paste0("^", file_name, "$"), recursive = TRUE, full.names = TRUE)
  cat(file_name, "files found:", length(files), "\n")
  map_dfr(files, ~ read_tsv(.x, show_col_types = FALSE, col_types = cols(.default = "c")) %>%
    mutate(mob_folder = basename(dirname(.x))))
}

# Load MOB-suite results

mob_table <- read_mob("contig_report\\.txt")

# How many isolates in the dataset have MOB-suite results

mob_cover <- mega %>%
  distinct(sample, Sector, sample_orig) %>%
  mutate(has_mob = sample_orig %in% mob_table$mob_folder)

mob_cover %>%
  filter(!has_mob) %>%
  count(Sector)

mob_summary <- mob_table %>%
  mutate(
    contig_id = str_remove(contig_id, " .*$"),
    contig_base = paste0(mob_folder, "_", contig_id),
    location = str_to_title(molecule_type)
  ) %>%
  select(contig_base, location, `rep_type(s)`, predicted_mobility) %>%
  distinct(contig_base, .keep_all = TRUE)

mob_table %>%
  filter(mob_folder %in% mega$sample_orig) %>%
  mutate(location = str_to_title(molecule_type)) %>%
  count(location)

# Add location to each BGC region

bgc_table <- bgc_table %>%
  left_join(mob_summary, by = "contig_base")
mega <- mega %>%
  left_join(mob_summary, by = "contig_base")

mean(!is.na(mega$location)) * 100

# One row per BGC region, with sector

bgc_loc <- mega %>% filter(!is.na(location), bgc_type != "terpene-precursor")

# one row per BGC class per region (hybrid regions counted under each class)

bgc_loc_class <- bgc_loc %>%
  unnest_longer(products) %>%
  filter(products != "terpene-precursor")

# 2. NOVEL ANALYSIS ----

mega %>% count(match_level)

# Novel BGC by Environment

mega %>%
  filter(bgc_type != "terpene-precursor") %>%
  group_by(Sector) %>%
  summarise(
    total_bgcs = n(),
    known = sum(match_level %in% c("Close match", "Distant match")),
    no_close_match = sum(match_level == "No close MIBiG match"),
    no_mibig_hit = sum(match_level == "No MIBiG match"),
    pct_not_known = round((no_close_match + no_mibig_hit) / total_bgcs * 100, 1)
  )

# Group KnownClusterBlast hits into the key compounds (15% similarity or more)

mega <- mega %>%
  mutate(
    cl = str_to_lower(compound_conf),
    compound_group = case_when(
      is.na(cl) ~ NA_character_,
      str_detect(cl, "colibactin") ~ "Colibactin",
      str_detect(cl, "^aryl polyene|^ape ") ~ "Aryl polyenes",
      str_detect(cl, "^microcin") ~ "Microcins",
      cl == "enterobactin" ~ "Enterobactin",
      cl == "aerobactin" ~ "Aerobactin",
      cl == "yersiniabactin" ~ "Yersiniabactin",
      TRUE ~ "Other"
    ),
    compound_group = factor(compound_group, levels = c(key_compounds, "Other"))
  ) %>%
  select(-cl)

# Check Other

mega %>%
  filter(compound_group == "Other") %>%
  count(compound_conf, sort = TRUE)

# Compound distribution by sector (close and distant matches only)

figS_compounds <- mega %>%
  filter(!is.na(compound_group)) %>%
  count(Sector, compound_group) %>%
  group_by(Sector) %>%
  mutate(proportion = n / sum(n)) %>%
  ggplot(aes(x = proportion, y = Sector, fill = compound_group)) +
  geom_col(colour = "white", linewidth = 0.3) +
  scale_fill_manual(values = compound_cols) +
  scale_x_continuous(labels = scales::percent) +
  labs(
    title = "Known compound matches by sector",
    subtitle = "KnownClusterBlast close and distant matches only",
    x = "Proportion of matched BGCs", y = NULL,
    fill = "Most similar known cluster"
  )

figS_compounds
save_fig(figS_compounds, "FigS_compounds_by_sector", width = 8)

# Isolates carrying each key compound, by sector

compound_prev <- expand_grid(final %>% select(sample, Sector), compound_group = key_compounds) %>%
  left_join(
    mega %>%
      filter(compound_group %in% key_compounds) %>%
      distinct(sample, compound_group) %>%
      mutate(compound_group = as.character(compound_group), has = TRUE),
    by = c("sample", "compound_group")
  ) %>%
  group_by(Sector, compound_group) %>%
  summarise(n = n(), with = sum(!is.na(has)), .groups = "drop") %>%
  mutate(
    prop = with / n,
    lo = map2_dbl(with, n, ~ binom.test(.x, .y)$conf.int[1]),
    hi = map2_dbl(with, n, ~ binom.test(.x, .y)$conf.int[2]),
    compound_group = factor(compound_group, levels = key_compounds)
  )

compound_prev

