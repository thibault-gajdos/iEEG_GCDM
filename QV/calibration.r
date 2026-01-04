############################################################
# qv_calibration.R  (UPDATED — Option B)
#
# Calibrates m-dependent slope thresholds using 4 benchmark
# processes:
#   - diffusion (Brownian + drift)
#   - fv_det     (deterministic drift)
#   - fv_intOU   (integrated OU velocity; FV, LIT-like)
#   - fv_piecewise (piecewise-linear random drift; adversarial FV)
#
# Uses the SAME core functions as the analysis pipeline:
#   - preaverage_series()
#   - compute_multiscale_RV()
#   - fit_loglog_slope()
#
# Output:
#   qv_calibration_thresholds.rds containing columns:
#     m, diff_q025, diff_q975,
#     fv_det_q025, fv_det_q975,
#     fv_ou_q025,  fv_ou_q975,
#     fv_pw_q025,  fv_pw_q975,
#     thr_diffusion, thr_fv
#
# Plus diagnostic plots:
#   - slope density/violin by model and m
#   - normalized variance signature by model and m
############################################################

rm(list = ls(all = TRUE))
setwd("~/thib/projects/LIT-DTDM/iEEG/")

library(dplyr)
library(tibble)
library(purrr)
library(ggplot2)

source("./library/quadratic_test.r")

############################################################
# PARAMETERS
############################################################

set.seed(123)

ks <- c(1, 2, 4, 8, 16, 32, 64)
ms <- c(1, 5, 9, 20)

n_rep <- 500
dt    <- 0.001

# diffusion parameters (for scale realism)
mu    <- 0.1
sigma <- 0.1

# integrated OU velocity parameters
alpha_ou <- 3
eta_ou   <- 1

# piecewise drift parameters (adversarial FV)
jump_rate <- 2     # expected slope changes per second
slope_sd  <- 0.5   # variability of slopes around mu

out_file <- "qv_calibration_thresholds.rds"

############################################################
# SIMULATION MODELS (single-trial series)
############################################################

simulate_series <- function(
  n      = 3000,
  dt     = 0.001,
  model  = c("diffusion", "fv_det", "fv_intOU", "fv_piecewise"),
  mu     = 0.1,
  sigma  = 0.1,
  alpha  = 3,
  eta    = 1,
  jump_rate = 2,
  slope_sd  = 0.5
) {
  model <- match.arg(model)
  time  <- seq(0, (n - 1) * dt, by = dt)

  if (model == "diffusion") {
    x <- cumsum(mu * dt + sigma * sqrt(dt) * rnorm(n))
    return(tibble(time = time, value = x))
  }

  if (model == "fv_det") {
    x <- mu * time
    return(tibble(time = time, value = x))
  }

  if (model == "fv_intOU") {
    # OU velocity integrated in time → finite variation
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

  stop("Unknown model.")
}

############################################################
# TRIAL-LEVEL DIAGNOSTICS (identical core to pipeline)
############################################################

compute_trial_slope_from_df <- function(df, m, ks) {
  dPA <- preaverage_series(df, m = m)
  if (is.null(dPA)) return(NA_real_)
  RV_df <- compute_multiscale_RV(dPA, ks)
  fit <- fit_loglog_slope(RV_df)
  fit$slope
}

compute_trial_signature_from_df <- function(df, m, ks, dt) {
        dPA <- preaverage_series(df, m = m)
        if (is.null(dPA)) {
                return(NULL)
        }
        n_inc <- length(dPA)

        rv <- compute_multiscale_RV(dPA, ks)

        rv %>%
            mutate(
                lag_time = k * dt,
                QV_rate  = ifelse(n_win >= 1, RV / (n_win * lag_time), NA_real_)
            ) %>%
            filter(is.finite(QV_rate), QV_rate > 0)
        
}



############################################################
# MONTE CARLO: slopes + signatures for one model & m
############################################################

sample_model <- function(model, n_rep, m, ks, dt, ...) {

  slopes <- numeric(n_rep)
  sigs   <- vector("list", n_rep)

  for (i in seq_len(n_rep)) {
    df <- simulate_series(model = model, dt = dt, ...)
    slopes[i] <- compute_trial_slope_from_df(df, m = m, ks = ks)
    sigs[[i]] <- compute_trial_signature_from_df(df, m = m, ks = ks, dt = dt)
  }

  list(
    slopes = slopes,
    sigs   = bind_rows(sigs, .id = "rep")
  )
}

############################################################
# CALIBRATION OVER m
############################################################

calibrate_thresholds <- function(
  ms, ks, n_rep, dt,
  mu, sigma,
  alpha_ou, eta_ou,
  jump_rate, slope_sd
) {

  calib_rows <- list()
  slopes_long <- list()
  sigs_long   <- list()

  for (m in ms) {

    message("Calibrating m = ", m)

    # ---- diffusion ----
    res_diff <- sample_model(
      model = "diffusion",
      n_rep = n_rep,
      m = m, ks = ks, dt = dt,
      mu = mu, sigma = sigma
    )

    # ---- FV deterministic drift ----
    res_fv_det <- sample_model(
      model = "fv_det",
      n_rep = n_rep,
      m = m, ks = ks, dt = dt,
      mu = mu
    )

    # ---- FV integrated OU velocity ----
    res_fv_ou <- sample_model(
      model = "fv_intOU",
      n_rep = n_rep,
      m = m, ks = ks, dt = dt,
      mu = mu, sigma = sigma,
      alpha = alpha_ou, eta = eta_ou
    )

    # ---- FV piecewise drift ----
    res_fv_pw <- sample_model(
      model = "fv_piecewise",
      n_rep = n_rep,
      m = m, ks = ks, dt = dt,
      mu = mu,
      jump_rate = jump_rate,
      slope_sd  = slope_sd
    )

    # ---- collect slope distributions (for plots) ----
    slopes_long[[length(slopes_long) + 1L]] <- tibble(
      m = m,
      slope = c(res_diff$slopes, res_fv_det$slopes, res_fv_ou$slopes, res_fv_pw$slopes),
      model = rep(
        c("diffusion", "fv_det", "fv_intOU", "fv_piecewise"),
        times = c(length(res_diff$slopes), length(res_fv_det$slopes),
                  length(res_fv_ou$slopes), length(res_fv_pw$slopes))
      )
    )

    # ---- collect signatures (for plots) ----
    sigs_long[[length(sigs_long) + 1L]] <- bind_rows(
      res_diff$sigs %>% mutate(m = m, model = "diffusion"),
      res_fv_det$sigs %>% mutate(m = m, model = "fv_det"),
      res_fv_ou$sigs %>% mutate(m = m, model = "fv_intOU"),
      res_fv_pw$sigs %>% mutate(m = m, model = "fv_piecewise")
    )

    # ---- quantiles ----
    diff_q025   <- quantile(res_diff$slopes,   0.025, na.rm = TRUE)
    diff_q975   <- quantile(res_diff$slopes,   0.975, na.rm = TRUE)

    fv_det_q025 <- quantile(res_fv_det$slopes, 0.025, na.rm = TRUE)
    fv_det_q975 <- quantile(res_fv_det$slopes, 0.975, na.rm = TRUE)

    fv_ou_q025  <- quantile(res_fv_ou$slopes,  0.025, na.rm = TRUE)
    fv_ou_q975  <- quantile(res_fv_ou$slopes,  0.975, na.rm = TRUE)

    fv_pw_q025  <- quantile(res_fv_pw$slopes,  0.025, na.rm = TRUE)
    fv_pw_q975  <- quantile(res_fv_pw$slopes,  0.975, na.rm = TRUE)

    # ---- thresholds used downstream ----
    thr_diffusion <- diff_q975
    thr_fv <- min(fv_det_q025, fv_ou_q025, fv_pw_q025)

    calib_rows[[as.character(m)]] <- tibble(
      m = m,
      diff_q025 = diff_q025,
      diff_q975 = diff_q975,
      fv_det_q025 = fv_det_q025,
      fv_det_q975 = fv_det_q975,
      fv_ou_q025  = fv_ou_q025,
      fv_ou_q975  = fv_ou_q975,
      fv_pw_q025  = fv_pw_q025,
      fv_pw_q975  = fv_pw_q975,
      thr_diffusion = thr_diffusion,
      thr_fv        = thr_fv
    )
  }

  list(
    calib = bind_rows(calib_rows),
    slopes_long = bind_rows(slopes_long),
    sigs_long = bind_rows(sigs_long)
  )
}

############################################################
# RUN
############################################################

res <- calibrate_thresholds(
  ms = ms, ks = ks, n_rep = n_rep, dt = dt,
  mu = mu, sigma = sigma,
  alpha_ou = alpha_ou, eta_ou = eta_ou,
  jump_rate = jump_rate, slope_sd = slope_sd
)

calib <- res$calib
slopes_long <- res$slopes_long
sigs_long <- res$sigs_long

print(calib)
saveRDS(calib, file = out_file)
message("Saved calibration: ", out_file)

############################################################
# DIAGNOSTIC PLOTS — SLOPES
############################################################

# 1) Violin + boxplot of slope distributions by model, faceted by m
ggplot(slopes_long %>% filter(is.finite(slope)),
       aes(x = model, y = slope, fill = model)) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.5) +
  facet_wrap(~ m, nrow = 1) +
  theme_bw() +
  labs(
    title = "Calibration: trial-level slope distributions",
    x = "Model",
    y = "Log–log slope"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

# 2) Density plot (often easier to compare overlap)
ggplot(slopes_long %>% filter(is.finite(slope)),
       aes(x = slope, fill = model)) +
  geom_density(alpha = 0.35) +
  facet_wrap(~ m, nrow = 2) +
  theme_bw() +
  labs(
    title = "Calibration: slope densities by m",
    x = "Slope",
    y = "Density"
  )

# 3) Plot calibrated thresholds over densities (diffusion upper tail, FV lower tail)
th_lines <- calib %>%
  select(m, thr_diffusion, thr_fv)

ggplot(slopes_long %>% filter(is.finite(slope)),
       aes(x = slope, fill = model)) +
  geom_density(alpha = 0.35) +
  facet_wrap(~ m, nrow = 2) +
  geom_vline(data = th_lines, aes(xintercept = thr_diffusion),
             inherit.aes = FALSE, linetype = "dashed", linewidth = 0.7) +
  geom_vline(data = th_lines, aes(xintercept = thr_fv),
             inherit.aes = FALSE, linetype = "dashed", linewidth = 0.7) +
  theme_bw() +
  labs(
    title = "Calibration: slope densities with thresholds (dashed)",
    x = "Slope",
    y = "Density"
  )

############################################################
# DIAGNOSTIC PLOTS — NORMALIZED VARIANCE SIGNATURE
############################################################

signature_summary <- sigs_long %>%
  filter(is.finite(QV_rate), QV_rate > 0) %>%
  group_by(m, model, k) %>%
  summarise(
    med = median(QV_rate, na.rm = TRUE),
    q25 = quantile(QV_rate, 0.25, na.rm = TRUE),
    q75 = quantile(QV_rate, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(
  signature_summary,
  aes(x = log10(k), y = log10(med), color = model, group = model)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.8) +
  geom_ribbon(
    aes(ymin = log10(q25), ymax = log10(q75), fill = model),
    alpha = 0.12,
    color = NA
  ) +
  facet_wrap(~ m, nrow = 2) +
  theme_bw() +
  labs(
    title = "Calibration: normalized variance signatures (trial-level)",
    x = "log10(k)",
    y = "log10 median QV rate"
  )

############################################################
# END
############################################################
