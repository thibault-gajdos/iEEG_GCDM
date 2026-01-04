###############################################################
## Aït-Sahalia–Jacod (AJ) calibration + test (non-overlap)
## with multi-scale slope across Δ
##
## Purpose
##   Discriminate (in short windows) between finite-variation and
##   diffusion-like behavior using p-power variations and AJ ratios.
##
## Features
##   - Pre-averaging (Jacod et al., 2009)
##   - Empirical calibration of the diffusion benchmark c_p*
##   - Dynamic grouping (subject/contact/category/…)
##   - Bootstrap test vs c_p*
##   - Multi-scale slope β: log(mean_ratio) ~ log(Delta)
##   - Collision-safe naming / stable unnesting
##
## References
##   - Jacod, Li, Mykland, Podolskij & Vetter (2009), Ann. Stat.
##   - Aït-Sahalia & Jacod (2014), *High-Frequency Financial Econometrics*
##
###############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(signal)
  library(ggplot2)
})

filter   <- dplyr::filter
butter   <- signal::butter
filtfilt <- signal::filtfilt

# ============================================================
# 0) CORE UTILITIES
# ============================================================

# Pre-averaging (Jacod et al., 2009)
preavg_jacod <- function(x, m) {
  n <- length(x)
  if (n < m) return(numeric(0))
  g <- (1:m)/m - 0.5
  out <- rep(NA_real_, n - m + 1)
  for (i in seq_len(n - m + 1)) out[i] <- sum(g * x[i:(i + m - 1)])
  out
}

# Non-overlapping p-variation V_p(Δ)=Σ|Δ_iX|^p with disjoint increments
pvar_nonoverlap <- function(x, L, p) {
  if (length(x) <= L) return(NA_real_)
  idx <- seq(1, length(x) - L, by = L)
  inc <- x[idx + L] - x[idx]
  sum(abs(inc)^p, na.rm = TRUE)
}

# AJ ratio R_p(k)=V_p(kΔ)/V_p(Δ) on a pre-averaged series
aj_ratio_p_nonoverlap <- function(series_pa, Delta, k = 2, p = 2.5) {
  n <- length(series_pa)
  if (!is.finite(n) || n <= Delta * k) return(tibble(scale = k, ratio = NA_real_))
  V1 <- pvar_nonoverlap(series_pa, L = Delta,   p = p)
  V2 <- pvar_nonoverlap(series_pa, L = Delta*k, p = p)
  tibble(scale = k, ratio = V2 / V1)
}

# ============================================================
# 1) OPTIONAL FILTER CHAINS (for calibration)
# ============================================================

bios_filter <- function(x, Fs) {
  cutoff <- 0.2 * (Fs/2)
  bf <- butter(5, cutoff/(Fs/2), type = "low")
  filtfilt(bf, x)
}
eeg_filter <- function(x, Fs) {
  Wn <- c(0.01, 40) / (Fs/2)
  bf <- butter(4, Wn, type = "pass")
  filtfilt(bf, x)
}
emg_filter <- function(x, Fs) {
  Wn <- 10 / (Fs/2)
  bf <- butter(3, Wn, type = "high")
  filtfilt(bf, x)
}
null_filter     <- function(x, Fs) x
bios_eeg_filter <- function(x, Fs) eeg_filter(bios_filter(x, Fs), Fs)
bios_emg_filter <- function(x, Fs) emg_filter(bios_filter(x, Fs), Fs)

# ============================================================
# 2) CALIBRATION: Brownian benchmark c_p*
# ============================================================

# Simulate Brownian (+ optional noise), filter + pre-avg → R_p(k)
calibrate_cp <- function(B, Fs, n, p, base_lag, k, m,
                         filter_fun, sigma_noise = 0) {
  dt  <- 1 / Fs
  out <- numeric(B)
  for (b in seq_len(B)) {
    dW <- rnorm(n, 0, sqrt(dt))
    X  <- cumsum(dW)
    if (sigma_noise > 0) X <- X + rnorm(n, 0, sigma_noise)
    Xf <- filter_fun(X, Fs)
    Xp <- preavg_jacod(Xf, m = m)
    if (length(Xp) > base_lag * k) {
      V1 <- pvar_nonoverlap(Xp, base_lag,   p)
      V2 <- pvar_nonoverlap(Xp, base_lag*k, p)
      out[b] <- V2 / V1
    } else out[b] <- NA_real_
  }
  out <- out[is.finite(out)]
  tibble(mean = mean(out), sd = sd(out), n_sims = length(out))
}

# Build calibration grid over (Δ, m, filter)
calibrate_grid <- function(B, Fs, n, p, k,
                           Deltas, Ms, filters,
                           sigma_noise = 0) {
  grid <- expand_grid(Delta = Deltas, m = Ms, filter_name = names(filters))
  grid %>%
    mutate(res = pmap(list(Delta, m, filter_name),
                      \(Δ, m_, filt) calibrate_cp(B, Fs, n, p, Δ, k, m_,
                                                  filters[[filt]], sigma_noise))) %>%
    unnest(res)
}

# ============================================================
# 3) TRIAL-LEVEL RATIOS
# ============================================================

# For each trial: detrend (optional) → preavg → AJ ratio
# Returns one row per trial × (Δ, m)
compute_trial_ratios <- function(data, Delta, k = 2, p = 2.5, m = 5,
                                 detrend = TRUE,
                                 trial_group_vars = c("subject","condition","trial")) {
  missing <- setdiff(trial_group_vars, names(data))
  if (length(missing) > 0)
    stop("Missing columns in data: ", paste(missing, collapse = ", "))

  data2 <- if (detrend) {
    data %>%
      group_by(across(all_of(trial_group_vars))) %>%
      group_modify(~{ fit <- lm(value ~ time, data = .x); .x$value <- resid(fit); .x }) %>%
      ungroup()
  } else data

  trial_series <- data2 %>%
    group_by(across(all_of(trial_group_vars))) %>%
    summarise(series = list(value), .groups = "drop")

  trial_series %>%
    mutate(preavg_series = map(series, ~ preavg_jacod(.x, m))) %>%
    mutate(ratios = map(preavg_series, ~ aj_ratio_p_nonoverlap(.x, Delta, k, p))) %>%
    unnest(ratios)
}

# ============================================================
# 4) BOOTSTRAP TEST vs c_p*
# ============================================================

# Return a named LIST (not tibble) — avoids name collisions on unnest
aj_test_calibrated <- function(ratios, c_star = NULL, k = 2, p = 2.5,
                               B = 1000, conf_level = 0.95,
                               alternative = c("two.sided","greater","less"),
                               na_rm = TRUE, seed = NULL) {
  alternative <- match.arg(alternative)
  x <- if (na_rm) ratios[is.finite(ratios)] else ratios
  n <- length(x)
  if (is.null(c_star)) c_star <- k^(p/2 - 1)

  if (n < 3L) {
    return(list(
      n = n, mean_ratio = mean(x),               # no c_star here (outer table keeps it)
      effect = NA_real_, se_boot = NA_real_, bias_boot = NA_real_,
      p_value = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
      conf_level = conf_level, B = B,
      method = "AJ bootstrap (n<3)"
    ))
  }

  if (!is.null(seed)) set.seed(seed)
  obs_mean   <- mean(x)
  boot_means <- replicate(B, mean(sample(x, n, replace = TRUE)))
  se_boot    <- sd(boot_means)
  bias_boot  <- mean(boot_means) - obs_mean
  alpha <- 1 - conf_level
  ci <- unname(quantile(boot_means, c(alpha/2, 1 - alpha/2)))
  diffs <- boot_means - mean(boot_means)
  obs_diff <- obs_mean - c_star
  pval <- switch(alternative,
                 "two.sided" = mean(abs(diffs) >= abs(obs_diff)),
                 "greater"   = mean(diffs >= obs_diff),
                 "less"      = mean(diffs <= obs_diff))

  list(
    n          = n,
    mean_ratio = obs_mean,
    effect     = obs_mean - c_star,
    se_boot    = se_boot,
    bias_boot  = bias_boot,
    p_value    = pmin(pmax(pval, 0), 1),
    ci_low     = ci[1],
    ci_high    = ci[2],
    conf_level = conf_level,
    B          = B,
    method     = "AJ ratio bootstrap (classical limits)"
  )
}

# ============================================================
# 5) MAIN GRID RUNNER + MULTI-SCALE SLOPE
# ============================================================

aj_test_grid <- function(data, Deltas, Ms,
                         k = 2, p = 2.5,
                         calibration_table = NULL,
                         calibration_filter_name = NULL,
                         group_vars = c("subject", "condition"),
                         B_boot = 1000, detrend = TRUE) {
        # --- Input sanity
        if (!all(group_vars %in% names(data))) {
                stop(
                        "Missing grouping variable(s): ",
                        paste(setdiff(group_vars, names(data)), collapse = ", ")
                )
        }

        # --- Compute trial-level ratios across the (Δ, m) grid
        #     Use map_dfr to avoid any unnest name collisions.
        grid_tbl <- tidyr::expand_grid(Delta = Deltas, m = Ms)
        trial_ratios_all <- pmap_dfr(grid_tbl, function(Delta, m) {
                out <- compute_trial_ratios(
                        data = data, Delta = Delta, k = k, p = p, m = m,
                        detrend = detrend, trial_group_vars = c(group_vars, "trial")
                )
                out$Delta <- Delta
                out$m <- m
                out
        })

        # --- Prepare c_star (calibrated or theoretical)
        if (!is.null(calibration_table)) {
                get_cstar <- function(D, m_) {
                        crow <- calibration_table[
                                calibration_table$Delta == D &
                                        calibration_table$m == m_ &
                                        calibration_table$filter_name == calibration_filter_name,
                        ]
                        if (nrow(crow) != 1L) {
                                stop(sprintf("Calibration lookup failed for Δ=%s, m=%s", D, m_))
                        }
                        crow$mean
                }
                cstar_df <- tidyr::expand_grid(Delta = Deltas, m = Ms) %>%
                        rowwise() %>%
                        mutate(c_star = get_cstar(Delta, m)) %>%
                        ungroup()
        } else {
                cstar_df <- tidyr::expand_grid(Delta = Deltas, m = Ms) %>%
                        mutate(c_star = k^(p / 2 - 1))
        }

        # --- Aggregate per group × (Δ, m), run AJ bootstrap vs c_star
        tests_long <- trial_ratios_all %>%
                left_join(cstar_df, by = c("Delta", "m")) %>%
                group_by(across(all_of(c(group_vars, "Delta", "m")))) %>%
                summarise(
                        ratios   = list(as.numeric(unlist(ratio))),
                        n_trials = dplyr::n(),
                        c_star   = dplyr::first(c_star),
                        .groups  = "drop"
                ) %>%
                mutate(test = map2(ratios, c_star, ~ aj_test_calibrated(.x, c_star = .y, k = k, p = p, B = B_boot))) %>%
                unnest_wider(test, names_sep = "__") %>% # produces test__mean_ratio, …
                rename_with(~ sub("^test__", "", .x)) %>% # strip "test__" → mean_ratio, se_boot, …
                mutate(
                        ref_noise = 1 / k,
                        ref_fv = k^(p - 1),
                        decision = case_when(
                                is.na(p_value) ~ "undetermined",
                                p_value >= 0.05 ~ "consistent with diffusion (Brownian)",
                                p_value < 0.05 & mean_ratio < c_star ~ "deviates below diffusion (noise-like)",
                                p_value < 0.05 & mean_ratio > c_star ~ "deviates above diffusion (finite-variation/jumps)"
                        )
                )

        # --- Multi-scale slope β across the SAME Δ grid (per group × m)
        if (!"mean_ratio" %in% names(tests_long)) {
                stop("Column `mean_ratio` not found; check aj_test_calibrated() return naming.")
        }

        slope_tbl <- tests_long %>%
                select(all_of(group_vars), m, Delta, mean_ratio) %>%
                group_by(across(all_of(c(group_vars, "m")))) %>%
                summarise(
                        n_scales = sum(is.finite(mean_ratio)),
                        slope_fit = list({
                                df <- tibble(Delta = Delta, mr = mean_ratio) %>%
                                        filter(is.finite(mr), is.finite(Delta))
                                if (nrow(df) >= 2) {
                                        fit <- lm(log(mr) ~ log(Delta), data = df)
                                        list(
                                                beta = unname(coef(fit)[2]),
                                                se = unname(summary(fit)$coefficients[2, 2]),
                                                p = unname(summary(fit)$coefficients[2, 4]),
                                                R2 = unname(summary(fit)$r.squared)
                                        )
                                } else {
                                        list(beta = NA_real_, se = NA_real_, p = NA_real_, R2 = NA_real_)
                                }
                        }),
                        .groups = "drop"
                ) %>%
                mutate(
                        beta_hat = map_dbl(slope_fit, "beta"),
                        beta_se = map_dbl(slope_fit, "se"),
                        beta_p = map_dbl(slope_fit, "p"),
                        beta_R2 = map_dbl(slope_fit, "R2")
                ) %>%
                select(-slope_fit)

        # --- Merge slope into test table and return a tidy tibble
        tests_long %>%
                left_join(slope_tbl, by = c(group_vars, "m")) %>%
                arrange(across(all_of(group_vars)), m, Delta)
}

# ============================================================
# 5-bis) AJ TEST ON PRECOMPUTED RATIOS
# ============================================================

aj_test_from_ratios <- function(ratio_df,
                                Deltas, Ms,
                                group_vars = c("subject","contact","category"),
                                k = 2, p = 2.5,
                                calibration_table = NULL,
                                calibration_filter_name = NULL,
                                B_boot = 1000) {

  if (!all(c("Delta","m","ratio") %in% names(ratio_df)))
    stop("ratio_df must contain Delta, m, ratio columns.")

  # --- derive list of grid values
  Deltas <- sort(unique(ratio_df$Delta))
  Ms     <- sort(unique(ratio_df$m))

  # --- Build c_star table
  if (!is.null(calibration_table)) {
    get_cstar <- function(D, m_) {
      crow <- calibration_table[
        calibration_table$Delta == D &
          calibration_table$m == m_ &
          calibration_table$filter_name == calibration_filter_name, ]
      if (nrow(crow) != 1L)
        stop(sprintf("Calibration lookup failed for Δ=%s, m=%s", D, m_))
      crow$mean
    }
    cstar_df <- tidyr::expand_grid(Delta = Deltas, m = Ms) %>%
      rowwise() %>% mutate(c_star = get_cstar(Delta, m)) %>% ungroup()
  } else {
    cstar_df <- tidyr::expand_grid(Delta = Deltas, m = Ms) %>%
      mutate(c_star = k^(p/2 - 1))
  }

  # --- Merge c_star
  df2 <- ratio_df %>% left_join(cstar_df, by = c("Delta","m"))

  # --- Group and run bootstrap tests
  tests <- df2 %>%
    group_by(across(all_of(c(group_vars,"Delta","m")))) %>%
    summarise(
      ratios   = list(as.numeric(ratio)),
      n_trials = dplyr::n(),
      c_star   = dplyr::first(c_star),
      .groups  = "drop"
    ) %>%
    mutate(test = purrr::map2(
      ratios, c_star,
      ~ aj_test_calibrated(.x, c_star = .y, k = k, p = p, B = B_boot)
    )) %>%
    tidyr::unnest_wider(test, names_sep = "__") %>%
    rename_with(~ sub("^test__", "", .x)) %>%
    mutate(
      ref_noise = 1 / k,
      ref_fv    = k^(p - 1),
      decision  = dplyr::case_when(
        is.na(p_value)                         ~ "undetermined",
        p_value >= 0.05                        ~ "consistent with diffusion (Brownian)",
        p_value < 0.05 & mean_ratio < c_star   ~ "deviates below diffusion (noise-like)",
        p_value < 0.05 & mean_ratio > c_star   ~ "deviates above diffusion (finite-variation/jumps)"
      )
    )

  # --- Compute multi-scale β
  slopes <- tests %>%
    select(all_of(group_vars), m, Delta, mean_ratio) %>%
    group_by(across(all_of(c(group_vars,"m")))) %>%
    summarise(
      slope_fit = list({
        df <- tibble(Delta = Delta, mr = mean_ratio) %>%
          filter(is.finite(mr), is.finite(Delta))
        if (nrow(df) >= 2) {
          fit <- lm(log(mr) ~ log(Delta), data = df)
          list(beta = coef(fit)[2],
               se   = summary(fit)$coefficients[2,2],
               p    = summary(fit)$coefficients[2,4],
               R2   = summary(fit)$r.squared)
        } else list(beta = NA, se = NA, p = NA, R2 = NA)
      }),
      .groups = "drop"
    ) %>%
    mutate(
      beta_hat = map_dbl(slope_fit, "beta"),
      beta_se  = map_dbl(slope_fit, "se"),
      beta_p   = map_dbl(slope_fit, "p"),
      beta_R2  = map_dbl(slope_fit, "R2")
    ) %>%
    select(-slope_fit)

  tests %>%
    left_join(slopes, by = c(group_vars, "m")) %>%
    arrange(across(all_of(group_vars)), m, Delta)
}


# ============================================================
# 6) Plot helper (optional)
# ============================================================

facet_auto <- function(df, group_vars) {
  gv <- group_vars[group_vars %in% names(df)]
  base <- ggplot(df, aes(factor(Delta), factor(m), fill = decision)) +
    geom_tile(color = "grey70") +
    scale_fill_manual(values = c(
      "consistent with diffusion (Brownian)"           = "forestgreen",
      "deviates below diffusion (noise-like)"          = "firebrick",
      "deviates above diffusion (finite-variation/jumps)" = "navy",
      "undetermined"                                   = "grey60"
    )) +
    labs(x = expression(Delta~"(lag in samples)"),
         y = "Pre-averaging m",
         title = "Aït-Sahalia–Jacod test (calibrated)",
         fill = "Decision") +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank())
  if (length(gv) >= 2) {
    base + facet_grid(reformulate(gv[2], gv[1]), labeller = label_wrap_gen(15))
  } else if (length(gv) == 1) {
    base + facet_wrap(reformulate(gv[1]), scales = "free_y")
  } else base
}
