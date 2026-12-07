# Figure 4 numerical helpers. Sourced by 02_compute_panel_tables.R.
# Sources: SanikaPaper/data/fig4_panels.R; VS/analysis/redraw_fig4de_davar_independent.R.
# Inputs and outputs are in memory. The calling script writes the tables.

# Convert standardized CD8 identifiers to the display labels used for pooling.
# Takes a character vector and returns a character vector of the same length.
pooled_state_label <- function(x) {
  out <- sub("^cd8_c[0-9]+_", "CD8 ", tolower(x), ignore.case = TRUE)
  out <- gsub("_", "-", out)
  replacements <- c(
    "t-teff" = "t-Teff", "p-tex" = "p-Tex", "tex" = "Tex",
    "teff" = "Teff", "tcm" = "Tcm", "trm" = "Trm",
    "tstr" = "Tstr", "tisg" = "Tisg", "tsen" = "Tsen",
    "tn" = "Tn", "tcf7" = "TCF7", "klrg1" = "KLRG1",
    "cd244" = "CD244", "sema4a" = "SEMA4A"
  )
  for (from in names(replacements)) {
    out <- gsub(from, replacements[[from]], out, ignore.case = TRUE)
  }
  out
}

# DerSimonian–Laird random-effects meta-analysis for a single cell state (z), 
#   combining effect sizes across multiple patient cohorts into one overall standardized effect size (Hedges' g).
# - Input rows contain d and both group sizes.
# - Returns one random-effects Hedges' g estimate and 95% CI, or NULL when no fit is possible.
# - Uses zero between-study variance for a single contributing cohort.
meta_one <- function(z) {
  # per study samples size for 1 and 0
  n1 <- z$n_response
  n0 <- z$n_nonresponse
  n <- n1 + n0
  
  # hedges' g small-sample correction
  correction <- 1 - 3 / (4 * n - 9)
  g <- correction * z$cohens_d
  
  # within-study variance (vi)
  variance <- (n / (n1 * n0)) + (g^2 / (2 * (n - 2)))
  
  ok <- is.finite(g) & is.finite(variance) & variance > 0
  g <- g[ok]
  variance <- variance[ok]
  cohorts <- z$cohort[ok]
  if (!length(g)) return(NULL)
  
  # fixed-effect inverse-variance weights
  w_fixed <- 1 / variance
  # initial theta fixed
  fixed <- sum(w_fixed * g) / sum(w_fixed)
  # cochran's Q
  q_stat <- sum(w_fixed * (g - fixed)^2)
  
  # demon for method of moments
  c_stat <- sum(w_fixed) - sum(w_fixed^2) / sum(w_fixed)
  # between-study variance (tau2)
  tau2 <- if (length(g) > 1 && is.finite(c_stat) && c_stat > 0) {
    max(0, (q_stat - (length(g) - 1)) / c_stat)
  } else 0
  
  # **random-effects weights**
  w_random <- 1 / (variance + tau2)
  #### Pooled random-effects estimate ####
  pooled <- sum(w_random * g) / sum(w_random)
  se <- sqrt(1 / sum(w_random))

  data.frame(
    state = z$state[1], state_label = pooled_state_label(z$state[1]),
    n_cohorts = length(g), cohorts = paste(cohorts, collapse = "; "),
    pooled_g = pooled, se = se,
    ci_low = pooled - 1.96 * se, ci_high = pooled + 1.96 * se,
    p_value = 2 * pnorm(-abs(pooled / se)), tau_squared = tau2,
    stringsAsFactors = FALSE
  )
}

# Convert one row per cohort and state into a numeric state-by-cohort matrix.
# Missing lineage/cohort combinations retain NA. Requires unique cohort-state keys.
effect_matrix <- function(effects) {
  x <- matrix(NA_real_, length(unique(effects$state)), length(unique(effects$cohort)),
              dimnames = list(unique(effects$state), unique(effects$cohort)))
  x[cbind(match(effects$state, rownames(x)), match(effects$cohort, colnames(x)))] <- effects$cohens_d
  x
}

# Calculate the response similarity across CD8 effects and align baseline rho by name.
# Expects effects in long format and a named baseline matrix covering all 11 cohorts.
# Returns two aligned matrices. Missing cohorts or nonfinite edges stop the calculation.
fig4_similarity <- function(effects, baseline) {
  response <- suppressWarnings(cor(effect_matrix(subset(effects, compartment == "CD8")),
                                   method = "spearman", use = "pairwise.complete.obs"))
  stopifnot(all(rownames(response) %in% rownames(baseline)))
  baseline <- baseline[rownames(response), rownames(response)]
  stopifnot(all(is.finite(response)), all(is.finite(baseline)))
  list(baseline = baseline, response = response)
}

# Pool CD8 effects in each of the five manuscript cohort sets, one fit per state.
# Takes the long effects table and returns a named list of summary data frames.
fig4_pooled <- function(effects) {
  effects <- subset(effects, compartment == "CD8" & is.finite(cohens_d))
  sets <- list(core = c("Sade", "VIG", "17169-sc", "Huuhtanen"),
               expanded = c("Sade", "VIG", "17169-sc", "Huuhtanen", "Riaz", "Aust", "Gide"),
               rl = c("Riaz", "Aust"), davar = "17169-sc", sg = c("Sade", "Gide"))
  lapply(sets, function(ids) {
    keep <- effects[effects$cohort %in% ids, ]
    do.call(rbind, 
            lapply(split(keep, keep$state), meta_one) #split whole data by state lists (based on the sets)
    )
  })
}
