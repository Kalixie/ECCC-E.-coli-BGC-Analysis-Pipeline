# V4. Nadira Robertson

# 0. Setup ----

# Load Libraries

library(tidyverse)
library(lme4)
library(vegan)

set.seed(42)

# Reference sector for odds ration

REF_SECTOR <- "Human"
YEAR_SECTORS <- c("Animal", "Environmental", "Human")

# Permanova minimum STs

ST_MIN <- 5

# Model Colours

model_cols <- c(
  "1. Sector" = "#86b6ef",
  "2. + ST" = "#3987e5",
  "3. + ST (no Food)" = "#1c5cab",
  "4. + ST + Year (no Food)" = "#0d366b"
)

# 1. Data set up ----

samples <- final %>%
  left_join(mlst, by = "sample") %>%
  mutate(
    Sector = fct_relevel(factor(Sector), REF_SECTOR),
    year_c = Year - median(Year)
  )

# Filter NA

d_st <- samples %>% filter(!is.na(ST))

# Presence/absence of each BGC class per isolate

pa <- samples %>%
  select(sample) %>%
  left_join(
    iso_class %>% distinct(sample, products) %>% mutate(present = 1L) %>%
      pivot_wider(names_from = products, values_from = present),
    by = "sample"
  ) %>%
  mutate(across(-sample, ~ replace_na(.x, 0L)))

# Classes in at least 1% of isolates

common_classes <- pa %>%
  select(-sample) %>%
  colMeans() %>%
  keep(~ .x >= 0.01) %>%
  names()

# 2. Model functions ----

# Use the bobyqa fitting method

ctrl <- glmerControl(optimizer = "bobyqa")

# For errors

try_fit <- function(expr) {
  tryCatch(
    expr,
    error = function(e) {
      message("Model failed", conditionMessage(e))
      NULL
    }
  )
}

# One p-value for Sector

sector_p <- function(model) {
  comparison <- drop1(model, test = "Chisq")
  last_column <- ncol(comparison)
  comparison["Sector", last_column]
}

# Records any complaints the model made while fitting

fit_note <- function(model) {
  if (!inherits(model, "merMod")) {
    return("")
  }

  notes <- model@optinfo$conv$lme4$messages

  if (isSingular(model)) {
    notes <- c(notes, "singular")
  }

  paste(notes, collapse = "; ")
}

# Sector Summary

sector_summary <- function(model) {
  coefs <- if (inherits(model, "merMod")) fixef(model) else coef(model)
  errors <- sqrt(diag(as.matrix(vcov(model))))

  is_sector <- startsWith(names(coefs), "Sector")
  coefs <- coefs[is_sector]
  errors <- errors[is_sector]

  tibble(
    Sector = sub("^Sector", "", names(coefs)),
    ratio  = exp(coefs),
    lo     = exp(coefs - 1.96 * errors),
    hi     = exp(coefs + 1.96 * errors)
  )
}


# Fit Models 1-4 on one outcome

run_models <- function(d, label, family = binomial) {
  d_yr <- d %>%
    filter(Sector %in% YEAR_SECTORS) %>%
    mutate(Sector = droplevels(Sector))
  models <- list(
    "1. Sector" = try_fit(glm(y ~ Sector, family = family, data = d)),
    "2. + ST" = try_fit(glmer(y ~ Sector + (1 | ST), family = family, data = d, control = ctrl)),
    "3. + ST (no Food)" = try_fit(glmer(y ~ Sector + (1 | ST), family = family, data = d_yr, control = ctrl)),
    "4. + ST + Year (no Food)" = try_fit(glmer(y ~ Sector + year_c + (1 | ST), family = family, data = d_yr, control = ctrl))
  )
  cat("Done", label, "\n")
  imap_dfr(models, function(m, model_name) {
    if (is.null(m)) {
      return(tibble(test = label, model = model_name))
    }
    sector_summary(m) %>%
      mutate(
        test = label, model = model_name, n = nobs(m),
        p_sector = sector_p(m), note = fit_note(m), .before = 1
      )
  })
}

# 3. GLMMs ----

## 3.1 BGC class carriage ----

class_results <- map_dfr(common_classes, function(cl) {
  run_models(d_st %>% left_join(pa %>% select(sample, y = all_of(cl)), by = "sample"), cl)
})

## 3.2 Plasmid location ----

plas <- bgc_loc_class %>%
  group_by(sample, products) %>%
  summarise(y = as.integer(any(location == "Plasmid")), .groups = "drop") %>%
  inner_join(d_st, by = "sample")

plasmid_classes <- plas %>%
  group_by(products) %>%
  summarise(n = n(), n_plasmid = sum(y)) %>%
  filter(n_plasmid >= 10, n - n_plasmid >= 10) %>%
  pull(products)

plasmid_results <- map_dfr(plasmid_classes, function(cl) {
  run_models(plas %>% filter(products == cl), paste0("On plasmid: ", cl))
})

## 3.3 Carries any BGC on a plasmid ----

plasmid_isolates <- bgc_loc %>%
  filter(location == "Plasmid") %>%
  distinct(sample) %>%
  pull(sample)

any_plasmid_results <- run_models(
  d_st %>% mutate(y = as.integer(sample %in% plasmid_isolates)),
  "Carries any plasmid BGC"
)

## 3.4 BGC count per isolate (Poisson) ----

d_count <- d_st %>% left_join(bgc_per_isolate %>% select(sample, y = bgc_count), by = "sample")

check <- glm(y ~ Sector, family = poisson, data = d_count)
sum(residuals(check, type = "pearson")^2) / check$df.residual

count_results <- run_models(d_count, "BGC count", family = poisson)

# 4. GLMM results ----

all_results <- bind_rows(class_results, plasmid_results, any_plasmid_results, count_results)

# Sector p-values, BH-adjusted across all outcomes within each model

p_table <- all_results %>%
  distinct(test, model, n, p_sector, note) %>%
  group_by(model) %>%
  mutate(p_adj = p.adjust(p_sector, method = "BH")) %>%
  ungroup()

p_table %>%
  select(test, model, p_adj) %>%
  pivot_wider(names_from = model, values_from = p_adj) %>%
  print(n = Inf, width = Inf)

# Isolates per model, and any fit warnings

p_table %>%
  select(test, model, n) %>%
  pivot_wider(names_from = model, values_from = n) %>%
  print(n = Inf, width = Inf)
p_table %>%
  filter(note != "") %>%
  select(test, model, note)

# Odds / rate ratios vs REF_SECTOR

or_table <- all_results %>%
  filter(!is.na(ratio)) %>%
  mutate(across(c(ratio, lo, hi), ~ round(.x, 2))) %>%
  select(test, model, Sector, ratio, lo, hi)
or_table %>% print(n = Inf)

format_p <- function(p) ifelse(is.na(p), "failed", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

fig_glmm_p <- p_table %>%
  mutate(result = case_when(
    is.na(p_adj) ~ "Model failed",
    p_adj < 0.05 ~ "Significant",
    TRUE ~ "Not significant"
  )) %>%
  ggplot(aes(x = model, y = fct_rev(fct_inorder(test)), fill = result)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = format_p(p_adj)), size = 3) +
  scale_fill_manual(values = c(
    "Significant" = "#86b6ef", "Not significant" = "#ecebe7",
    "Model failed" = "white"
  )) +
  labs(
    title = "Isolation source effect after adding ST and year",
    subtitle = "BH-adjusted likelihood-ratio p-values",
    x = NULL, y = NULL, fill = NULL
  ) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 20, hjust = 1))

fig_glmm_p
save_fig(fig_glmm_p, "FigS_glmm_pvalues", width = 8, height = 7)

fig_glmm_pred <- all_results %>%
  filter(test != "BGC count", !is.na(predicted)) %>%
  ggplot(aes(x = Sector, y = predicted * 100, fill = model)) +
  geom_col(position = position_dodge(width = 0.8, preserve = "single"), width = 0.75) +
  facet_wrap(~test, scales = "free_y") +
  scale_fill_manual(values = model_cols) +
  labs(
    title = "% by sector: raw vs adjusted",
    x = NULL, y = "Predicted %", fill = NULL
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")

fig_glmm_pred
save_fig(fig_glmm_pred, "FigS_glmm_predicted", width = 10, height = 8)

# 5. PERMANOVA ----

X <- pa %>%
  column_to_rownames("sample") %>%
  as.matrix()

meta <- d_st %>%
  mutate(lineage = fct_lump_min(factor(ST), min = ST_MIN, other_level = "Other")) %>%
  filter(rowSums(X[sample, , drop = FALSE]) > 0)

dist_j <- vegdist(X[meta$sample, ], method = "jaccard", binary = TRUE)

adonis2(dist_j ~ Sector, data = meta, permutations = 999, parallel = 7)

perm_all <- adonis2(dist_j ~ Sector + lineage,
  data = meta,
  permutations = 999, by = "margin", parallel = 7
)
perm_all

permutest(betadisper(dist_j, meta$Sector), permutations = 999, parallel = 7)

# R² per factor

fig_permanova <- as.data.frame(perm_all) %>%
  rownames_to_column("factor") %>%
  filter(!factor %in% c("Residual", "Total")) %>%
  mutate(factor = recode(factor, lineage = "ST")) %>%
  ggplot(aes(x = R2 * 100, y = reorder(factor, R2))) +
  geom_col(fill = cat_cols[1], width = 0.6) +
  geom_text(aes(label = paste0(round(R2 * 100, 1), "%")), hjust = -0.2, size = 3.5) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "Variation in BGC content explained by each factor",
    subtitle = "PERMANOVA (Jaccard), each factor's own contribution",
    x = "% variation explained (R²)", y = NULL
  )

fig_permanova
save_fig(fig_permanova, "FigS_permanova_r2", width = 6, height = 3)
