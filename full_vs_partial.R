# =============================================================================
# full_vs_partial.R: do full and partial migrants differ from EACH OTHER?
#
# The main report compares each group with sedentary species. That alone can't
# show that full and partial migrants differ, so this tests the contrast
#   migratory coefficient - partial coefficient
# in the HWI + migration + mass model (PGLS, Pagel's lambda), on 1,000 trees,
# with all species and without shorebirds (Charadriiformes).
#
# Run from the Final_Team8 folder:  Rscript full_vs_partial.R
# =============================================================================
library(tidyverse)
library(future.apply)

# Reuse the packages, data cleaning and trees from Shorebird_Check_1000trees.Rmd
# (everything above its slow "run-all-trees" chunk)
code <- readLines(knitr::purl("Shorebird_Check_1000trees.Rmd",
                              tempfile(fileext = ".R"), quiet = TRUE))
eval(parse(text = code[seq_len(grep("run-all-trees", code)[1] - 1)]))

# One tree, one set of species, one egg-shape measure
contrast_one <- function(tree, keep, resp, label) {
  d <- egg_dat[keep, ]
  m <- phylolm::phylolm(as.formula(paste(resp, "~ HWI + migration + log_mass")),
                        data = d, phy = ape::keep.tip(tree, keep), model = "lambda")
  b  <- coef(m)
  V  <- vcov(m)
  df <- nrow(d) - length(b)
  p_val <- function(est, se) 2 * pt(-abs(est / se), df)

  full    <- unname(b["migrationmigratory"])               # full migrants vs sedentary
  partial <- unname(b["migrationpartial"])                 # partial migrants vs sedentary
  se_full    <- sqrt(V["migrationmigratory", "migrationmigratory"])
  se_partial <- sqrt(V["migrationpartial", "migrationpartial"])

  # Standard error of a difference: Var(a - b) = Var(a) + Var(b) - 2 Cov(a, b)
  diff    <- full - partial
  se_diff <- sqrt(se_full^2 + se_partial^2 - 2 * V["migrationmigratory", "migrationpartial"])

  data.frame(dataset = label, response = resp, n_species = nrow(d),
             full_vs_partial = diff, se = se_diff, p = p_val(diff, se_diff),
             full_vs_sed = full, p_full_vs_sed = p_val(full, se_full),
             partial_vs_sed = partial, p_partial_vs_sed = p_val(partial, se_partial))
}

contrast_tree <- function(tree) {
  rbind(contrast_one(tree, all_sp,   "asym",  "All species"),
        contrast_one(tree, no_shore, "asym",  "Without shorebirds"),
        contrast_one(tree, all_sp,   "ellip", "All species"),
        contrast_one(tree, no_shore, "ellip", "Without shorebirds"))
}

plan(multisession, workers = max(1, availableCores(omit = 2)))
contrasts <- bind_rows(future_lapply(phy, contrast_tree), .id = "tree") %>%
  mutate(tree = as.integer(tree))
plan(sequential)

write_csv(contrasts, "full_vs_partial_1000trees.csv")

contrasts %>%
  group_by(response, dataset) %>%
  summarise(trees = n(),
            median_diff = median(full_vs_partial),
            median_p = median(p),
            pct_trees_sig = 100 * mean(p < 0.05),
            .groups = "drop") %>%
  as.data.frame() %>%
  print(digits = 3)
