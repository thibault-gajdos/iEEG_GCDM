############################################################
# pipeline_decision_qv_multi_m_full.R
#
# Multi-m trial-level QV analysis for iEEG decision window
#   t ∈ [0, RT - tau]
#
# Outputs:
#   - trial-level slopes
#   - contact-level classification (Option B)
#   - normalized variance signature plots
#
# Requires calibration file with columns:
#   m, diff_q975, fv_det_q025, fv_ou_q025, fv_pw_q025
############################################################

rm(list = ls(all = TRUE))
setwd("~/thib/projects/LIT-DTDM/iEEG/QV/")

source("./library/quadratic_test.r")

library(arrow)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(future)
library(furrr)

options(arrow.skip_nul = TRUE)
plan(multisession, workers = max(1, parallel::detectCores() - 1))

############################################################
# PARAMETERS
############################################################

ks  <- c(1, 2, 4, 8, 16, 32, 64)
ms  <- c(1, 5, 9, 20)
tau <- 0.1

calib_file <- "./results/qv_calibration_thresholds.rds"

############################################################
# HELPERS
############################################################

compute_resp_relation <- function(side, effector) {
  if (is.na(side) || is.na(effector)) return(NA_character_)
  if ((side == "left_side"  && effector == "left_hand") ||
      (side == "right_side" && effector == "right_hand"))
    "ipsi"
  else
    "contra"
}

extract_decision_window <- function(df_trial, tau) {
  RT_val <- unique(df_trial$RT)
  if (length(RT_val) != 1L || is.na(RT_val) || RT_val <= tau)
    return(NULL)

  df_trial %>%
    filter(time >= 0, time <= RT_val - tau) %>%
    arrange(time) %>%
    transmute(time = time, value = HFA)
}

############################################################
# TRIAL-LEVEL SLOPE
############################################################

compute_trial_slope <- function(df_trial, ks, m, tau) {

  df_dec <- extract_decision_window(df_trial, tau)
  if (is.null(df_dec) || nrow(df_dec) < (m + 2L))
    return(NULL)

  dPA <- preaverage_series(df_dec, m = m)
  if (is.null(dPA))
    return(NULL)

  RV_df <- compute_multiscale_RV(dPA, ks)
  fit   <- fit_loglog_slope(RV_df)

  if (is.na(fit$slope))
    return(NULL)

  tibble(slope = fit$slope)
}

############################################################
# TRIAL-LEVEL SIGNATURE
############################################################

compute_trial_signature <- function(df_trial, ks, m, tau, dt) {

  df_dec <- extract_decision_window(df_trial, tau)
  if (is.null(df_dec) || nrow(df_dec) < (m + 2L))
    return(NULL)

  dPA <- preaverage_series(df_dec, m = m)
  if (is.null(dPA))
    return(NULL)

  n_inc <- length(dPA)

    rv <- compute_multiscale_RV(dPA, ks)  # uses overlap_frac default 0.5

    rv %>%
        mutate(
            lag_time = k * dt,
            QV_rate  = ifelse(n_win >= 1, RV / (n_win * lag_time), NA_real_)
        ) %>%
        filter(is.finite(QV_rate), QV_rate > 0)
    
}

############################################################
# CONTACT-LEVEL PROCESSING (MULTI-m)
############################################################

compute_contact_multi_m <- function(ds, contact_id, ks, ms, tau, dt) {

  df <- ds %>%
    filter(contact == contact_id) %>%
    select(subject, contact, category, trial,
           time, HFA, RT, side, effector) %>%
    collect() %>%
    mutate(resp_relation = map2_chr(side, effector, compute_resp_relation))

  if (nrow(df) == 0L)
    return(list(slopes = tibble(), sig = tibble()))

  slopes_out <- list()
  sig_out    <- list()

  for (rel in unique(df$resp_relation)) {

    if (is.na(rel)) next
    df_rel <- df %>% filter(resp_relation == rel)

    for (tr in unique(df_rel$trial)) {

      df_trial <- df_rel %>% filter(trial == tr)

      for (m in ms) {

        sl <- compute_trial_slope(df_trial, ks, m, tau)
        if (!is.null(sl)) {
          slopes_out[[length(slopes_out) + 1L]] <- sl %>%
            mutate(
              subject       = df$subject[1],
              contact       = contact_id,
              category      = df$category[1],
              resp_relation = rel,
              trial         = tr,
              m             = m
            )
        }

        sig <- compute_trial_signature(df_trial, ks, m, tau, dt)
        if (!is.null(sig)) {
          sig_out[[length(sig_out) + 1L]] <- sig %>%
            mutate(
              subject       = df$subject[1],
              contact       = contact_id,
              category      = df$category[1],
              resp_relation = rel,
              trial         = tr,
              m             = m
            )
        }
      }
    }
  }

  list(
    slopes = bind_rows(slopes_out),
    sig    = bind_rows(sig_out)
  )
}

############################################################
# RUN PIPELINE
############################################################

data_dir <- "../data/data_unfiltered/"
files <- list.files(
        data_dir,
        pattern = "^iEEG_long_S\\d+\\.parquet$",
        full.names = TRUE
)



infer_dt <- function(fp) {
  open_dataset(fp) %>%
    select(time) %>%
    head(5000) %>%
    collect() %>%
    arrange(time) %>%
    summarise(dt = median(diff(time))) %>%
    pull(dt)
}

dt_hat <- infer_dt(files[1])

res_all <- future_map(
  files,
  function(fp) {
    ds <- open_dataset(fp)
    contacts <- ds %>% select(contact) %>% distinct() %>% collect() %>% pull()
    map(contacts, ~ compute_contact_multi_m(ds, .x, ks, ms, tau, dt_hat))
  },
  .progress = TRUE
)

slopes_all    <- bind_rows(map(res_all, ~ bind_rows(map(.x, "slopes"))))
signature_all <- bind_rows(map(res_all, ~ bind_rows(map(.x, "sig"))))

save(slopes_all, file = "./results/slopes_all.rdata")
save(signature_all, file = './results/signature_all.rdata')

############################################################
# CONTACT-LEVEL AGGREGATION + CLASSIFICATION
############################################################

results_contact <- slopes_all %>%
  group_by(m, subject, contact, category, resp_relation) %>%
  summarise(
    median_slope = median(slope, na.rm = TRUE),
    n_trials     = n(),
    .groups = "drop"
  )

calib <- readRDS(calib_file)

results_contact <- results_contact %>%
        left_join(calib, by = "m") %>%
        mutate(
                thr_fv = pmin(fv_det_q025, fv_ou_q025, fv_pw_q025),
                classification = case_when(
                        median_slope <= diff_q975 ~ "diffusion_like",
                        median_slope >= thr_fv ~ "fv_like",
                        TRUE ~ "inconclusive"
                )
        )

save(results_contact, file = './results/results_contact.rdata')

############################################################
# PLOTS — SLOPES
############################################################

plot_slopes <- ggplot(
        slopes_all %>% filter(m<20),
        aes(x = category, y = slope, fill = resp_relation)
) +
        geom_violin(trim = FALSE, scale = "width") +
        geom_boxplot(width = 0.12, outlier.shape = NA) +
        geom_hline(yintercept = c(0, 1), linetype = "dashed") +
        facet_grid(m ~ resp_relation) +
        theme_bw() +
        labs(
                title = "Trial-level QV slope distributions (multi-m)",
                y = "Log–log slope"
        )

ggsave(plot_slopes, file = "./plots/plot_slopes.pdf")

############################################################
# PLOTS — NORMALIZED VARIANCE SIGNATURE
############################################################

signature_summary <- signature_all %>%
  group_by(m, category, resp_relation, k) %>%
  summarise(
    med = median(QV_rate, na.rm = TRUE),
    q25 = quantile(QV_rate, 0.25, na.rm = TRUE),
    q75 = quantile(QV_rate, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

plot_var_sig <-ggplot(
        signature_summary%>% filter(m<20),
        aes(
                x = log10(k),
                y = log10(med),
                color = resp_relation,
                group = resp_relation
        )
) +
        geom_line(linewidth = 1) +
        geom_point(size = 2) +
        geom_ribbon(
                aes(ymin = log10(q25), ymax = log10(q75), fill = resp_relation),
                alpha = 0.2,
                color = NA
        ) +
        facet_grid(m ~ category, scales = "free_y") +
        theme_bw() +
        labs(
                title = "Normalized variance signatures (trial-level, multi-m)",
                x = "log10(k)",
                y = "log10 median QV rate"
        )

ggsave(plot_var_sig, file = "./plots/plot_var_sig.pdf")

############################################################
# MAIN TESTS
############################################################

############################################################
# stats_pipeline_optionA_m159.R
#
# Goal:
#   For each (m ∈ {1,5,9}, resp_relation ∈ {ipsi, contra}, category),
#   test whether the proportion of diffusion-like contacts exceeds
#   what is expected under finite-variation dynamics (Option A).
#
# Option A:
#   Estimate p0^(m) = FV false-positive rate for diffusion-like classification,
#   from Monte Carlo simulations of FV benchmark processes, using the SAME
#   slope estimator + the SAME diffusion threshold thr_diffusion^(m).
#
# Test:
#   K ~ Binomial(N, p0^(m)), one-sided alternative "greater"
#   (i.e., diffusion-like rate > FV false positive rate).
#
# Inputs needed:
#   - results_contact (already computed by your pipeline)
#   - core QV functions via source("./library/quadratic_test.r")
#
############################################################


# load("results_contact.rdata")


ms_keep <- c(1L, 5L, 9L)

df_obs <- results_contact %>%
  transmute(
    m = as.integer(m),
    subject = as.character(subject),
    contact = as.character(contact),
    category = as.character(category),
    resp_relation = as.character(resp_relation),
    classification = as.character(classification)
  ) %>%
  filter(m %in% ms_keep,
         resp_relation %in% c("ipsi","contra")) %>%
  mutate(is_diff = classification == "diffusion_like")

# Observed counts per stratum
obs_counts <- df_obs %>%
  group_by(m, resp_relation, category) %>%
  summarise(
    N = n(),
    K = sum(is_diff),
    obs_rate = mean(is_diff),
    .groups = "drop"
  )

print(obs_counts)

############################################################
# 2) Monte Carlo under FV benchmarks to estimate p0^(m)
# We need p0^(m) = P_FV( slope <= thr_diffusion^(m) ).
#
# Important: thr_diffusion^(m) should be the SAME threshold used
# in your contact classification. In your results_contact it is constant
# within m, so we can extract it from there.

# Extract thr_diffusion^(m) from results_contact
thr_tbl <- results_contact %>%
  transmute(m = as.integer(m),
            thr_diffusion = as.numeric(thr_diffusion)) %>%
  filter(m %in% ms_keep) %>%
  distinct() %>%
  group_by(m) %>%
  summarise(thr_diffusion = unique(thr_diffusion)[1], .groups = "drop")


print(thr_tbl)

# --- FV simulation models (same as your calibration) ---
simulate_series_FV <- function(
  n = 3000,
  dt = 0.001,
  model = c("fv_det", "fv_intOU", "fv_piecewise"),
  mu = 0.1,
  alpha = 3,
  eta = 1,
  jump_rate = 2,
  slope_sd  = 0.5
) {
  model <- match.arg(model)
  time  <- seq(0, (n - 1) * dt, by = dt)

  if (model == "fv_det") {
    x <- mu * time
    return(tibble(time = time, value = x))
  }

  if (model == "fv_intOU") {
    u <- numeric(n)
    x <- numeric(n)
    for (i in 2:n) {
      u[i] <- u[i-1] + (-alpha * u[i-1]) * dt + eta * sqrt(dt) * rnorm(1)
      x[i] <- x[i-1] + (mu + u[i]) * dt
    }
    return(tibble(time = time, value = x))
  }

  if (model == "fv_piecewise") {
    x <- numeric(n)
    slope <- rnorm(1, mean = mu, sd = slope_sd)
    for (i in 2:n) {
      if (runif(1) < jump_rate * dt) {
        slope <- rnorm(1, mean = mu, sd = slope_sd)
      }
      x[i] <- x[i-1] + slope * dt
    }
    return(tibble(time = time, value = x))
  }

  stop("Unknown FV model.")
}

# --- slope estimator (same estimator as in pipeline) ---
estimate_trial_slope <- function(df, m, ks) {
  dPA <- preaverage_series(df, m = m)
  if (is.null(dPA)) return(NA_real_)
  rv  <- compute_multiscale_RV(dPA, ks)   # uses overlap as in your code
  fit <- fit_loglog_slope(rv)
  fit$slope
}

# --- Estimate FV false-positive rate for a given m and model ---
estimate_p0_for_model <- function(m, thr_diff, model,
                                  n_rep = 2000,
                                  n = 3000,
                                  dt = 0.001,
                                  ks = c(1,2,4,8,16,32,64),
                                  mu = 0.1,
                                  alpha = 3,
                                  eta = 1,
                                  jump_rate = 2,
                                  slope_sd = 0.5,
                                  seed = 1) {
  set.seed(seed)

  slopes <- replicate(n_rep, {
    df <- simulate_series_FV(n = n, dt = dt, model = model,
                            mu = mu, alpha = alpha, eta = eta,
                            jump_rate = jump_rate, slope_sd = slope_sd)
    estimate_trial_slope(df, m = m, ks = ks)
  })

  slopes <- slopes[is.finite(slopes)]
  p0 <- mean(slopes <= thr_diff)  # FV misclassified as diffusion-like
  tibble(m = m, model = model, p0 = p0, n_eff = length(slopes))
}

# ---- Parameters: match your calibration as closely as possible ----
ks_used <- c(1, 2, 4, 8, 16, 32, 64)
dt_sim <- dt_hat          # set this from your pipeline
T_sec  <- 1               # or median decision-window length
n_sim  <- floor(T_sec / dt_sim) + 1


# You can increase n_rep if you want tighter p0 estimates.
# (n_rep=2000 typically gives standard error <= ~1% when p0 ~ 0.05)
n_rep_p0 <- 10000

fv_models <- c("fv_det", "fv_intOU", "fv_piecewise")

p0_long <- purrr::pmap_dfr(
  expand.grid(
    m = ms_keep,
    model = fv_models,
    stringsAsFactors = FALSE
  ),
  function(m, model) {
    thr <- thr_tbl$thr_diffusion[thr_tbl$m == m]
    estimate_p0_for_model(
  m = m,
  thr_diff = thr,
  model = model,
  n_rep = n_rep_p0,
  ks = ks_used,
  dt = dt_sim,
  n  = n_sim,
  seed = 1
)

  }
)

print(p0_long)

# Conservative Option: worst-case across FV models (max p0)
p0_tbl <- p0_long %>%
  group_by(m) %>%
  summarise(
    p0 = max(p0, na.rm = TRUE),
    .groups = "drop"
  )

print(p0_tbl)

############################################################
# 3) Binomial tests per (m, resp_relation, category)
############################################################

test_tbl <- obs_counts %>%
  left_join(p0_tbl, by = "m") %>%
  mutate(
    p_value = purrr::pmap_dbl(
      list(K, N, p0),
      function(K, N, p0) binom.test(K, N, p = p0, alternative = "greater")$p.value
    ),
    p_adj_BH = p.adjust(p_value, method = "BH")
  ) %>%
  arrange(m, resp_relation, category)

print(test_tbl, n = 100)


write.csv(test_tbl, "./results/binom_tests_optionA_m159.csv", row.names = FALSE)



############################################################
# SUPP TESTS
############################################################

#
# Contact-level statistical tests for QV results:
#    Are diffusion-like contacts enriched in some categories?
#
# Input:
#   results_contact (tibble) with columns:
#     m, subject, contact, category, resp_relation, classification
#
# classification ∈ { "diffusion_like", "fv_like", "inconclusive" }
#
# Strategy:
#   - Work at CONTACT level (already aggregated across trials)
#   - Treat "diffusion_like" vs "not diffusion_like" (conservative)
#   - Test category differences separately for each (m, resp_relation)
#



############################################################
# 0) Sanity checks
############################################################

stopifnot(exists("results_contact"))

req <- c("m","subject","contact","category","resp_relation","classification")
stopifnot(all(req %in% names(results_contact)))

df <- results_contact %>%
  transmute(
    m = as.integer(m),
    subject = as.character(subject),
    contact = as.character(contact),
    category = as.character(category),
    resp_relation = as.character(resp_relation),
    is_diff = classification == "diffusion_like"
  )

############################################################
# 1) DESCRIPTIVE SUMMARY (rates only)
############################################################

diffusion_rates <- df %>%
  group_by(m, resp_relation, category) %>%
  summarise(
    n_contacts = n(),
    n_diffusion_like = sum(is_diff),
    diffusion_rate = mean(is_diff),
    .groups = "drop"
  )

print(diffusion_rates, n = 100)

############################################################
# 2) PAIRWISE CATEGORY COMPARISONS (Fisher exact test)
############################################################

pairwise_fisher <- function(dat, min_n = 10) {

  cats <- sort(unique(dat$category))
  if (length(cats) < 2) return(tibble())

  combn(cats, 2, simplify = FALSE) |>
    purrr::map_dfr(function(p) {

      d2 <- dat %>% filter(category %in% p)

      # Force a 2x2 table even if one level is absent in the data
      tab <- table(
        factor(d2$category, levels = p),
        factor(d2$is_diff, levels = c(FALSE, TRUE))
      )

      n_by_cat <- rowSums(tab)

      # If one category has too few contacts, skip
      if (any(n_by_cat < min_n)) {
        return(tibble(
          cat1 = p[1], cat2 = p[2],
          n1 = n_by_cat[1], n2 = n_by_cat[2],
          diff_rate1 = ifelse(n_by_cat[1] > 0, tab[1, "TRUE"] / n_by_cat[1], NA_real_),
          diff_rate2 = ifelse(n_by_cat[2] > 0, tab[2, "TRUE"] / n_by_cat[2], NA_real_),
          odds_ratio = NA_real_,
          p_value = NA_real_
        ))
      }

      # If there is no variation (all diff or all non-diff), Fisher is undefined/informative
      if (sum(tab[, "TRUE"]) == 0 || sum(tab[, "FALSE"]) == 0) {
        return(tibble(
          cat1 = p[1], cat2 = p[2],
          n1 = n_by_cat[1], n2 = n_by_cat[2],
          diff_rate1 = tab[1, "TRUE"] / n_by_cat[1],
          diff_rate2 = tab[2, "TRUE"] / n_by_cat[2],
          odds_ratio = NA_real_,
          p_value = NA_real_
        ))
      }

      ft <- fisher.test(tab)

      tibble(
        cat1 = p[1], cat2 = p[2],
        n1 = n_by_cat[1], n2 = n_by_cat[2],
        diff_rate1 = tab[1, "TRUE"] / n_by_cat[1],
        diff_rate2 = tab[2, "TRUE"] / n_by_cat[2],
        odds_ratio = unname(ft$estimate),
        p_value = ft$p.value
      )
    })
}


fisher_results <- df %>%
  group_by(m, resp_relation) %>%
  group_modify(~ pairwise_fisher(.x, min_n = 10)) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"))

print(fisher_results)

############################################################
# 3) SUBJECT-STRATIFIED PERMUTATION TEST (ROBUSTNESS)
############################################################

# Tests the difference in diffusion-like rate between two categories,
# shuffling category labels WITHIN SUBJECT.

perm_test_subject <- function(dat, catA, catB, B = 10000, seed = 1) {

  set.seed(seed)

  d2 <- dat %>% filter(category %in% c(catA, catB))
  if (nrow(d2) == 0) return(tibble())

  obs <- with(d2,
              mean(is_diff[category == catA]) -
              mean(is_diff[category == catB]))

  perm_stats <- replicate(B, {
    dperm <- d2 %>%
      group_by(subject) %>%
      mutate(category_perm = sample(category, n(), replace = FALSE)) %>%
      ungroup()

    mean(dperm$is_diff[dperm$category_perm == catA]) -
      mean(dperm$is_diff[dperm$category_perm == catB])
  })

  tibble(
    catA = catA,
    catB = catB,
    obs_diff_rate = obs,
    p_perm = mean(abs(perm_stats) >= abs(obs))
  )
}

# Choose contrasts you actually care about
contrasts <- tribble(
  ~catA, ~catB,
  "EffectorSelective", "Unclassified",
  "EffectorSelective", "Abstract"
)

perm_results <- df %>%
  group_by(m, resp_relation) %>%
  group_modify(~ {
    dat <- .x
    map_dfr(seq_len(nrow(contrasts)), function(i) {
      perm_test_subject(dat,
                        contrasts$catA[i],
                        contrasts$catB[i],
                        B = 10000)
    })
  }) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p_perm, method = "BH"))

print(diffusion_rates, n = 100)
print(fisher_results, n = 100)
print(perm_results, n =100)

############################################################
# END
############################################################

data_dir <- "../data/data_unfiltered/"
files <- list.files(data_dir, pattern = "^iEEG_long_S\\d+\\.parquet$", full.names = TRUE)

tau <- 0.1

df_rt <- open_dataset(files) %>%
        select(subject, trial, RT) %>%
        distinct() %>% # one row per (subject, trial)
        filter(is.finite(RT), RT > tau) %>%
        mutate(win_len = RT - tau) %>%        
  collect()

median_win <- median(df_rt$win_len, na.rm = TRUE)
quant_win  <- quantile(df_rt$win_len, probs = c(0.1, 0.25, 0.5, 0.75, 0.9), na.rm = TRUE)
RT  <- quantile(df_rt$RT, probs = c(0.1, 0.25, 0.5, 0.75, 0.9), na.rm = TRUE)

median_win ##  0.9342795
quant_win
##       10%       25%       50%       75%       90% 
## 0.5337692 0.7138646 0.9342795 1.2408366 1.5507306 
RT
## > RT
##       10%       25%       50%       75%       90%
## 0.6337692 0.8138646 1.0342795 1.3408366 1.6507306

ecdf(df_rt$RT)(.6)
##  0.07593799
