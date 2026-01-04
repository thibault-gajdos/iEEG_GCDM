############################################################
# qv_core.R
#
# Core time-series utilities for multi-scale quadratic
# variation analysis.
#
# Assumptions:
#   - Input data frame has columns:
#       time   : numeric, increasing
#       value  : numeric
#
# No subject / trial / RT logic here.
############################################################

library(dplyr)
library(tibble)

############################################################
# 1. Pre-averaging / increment extraction
############################################################

# Returns a vector of increments (raw or pre-averaged)
preaverage_series <- function(df, m = 1) {

  stopifnot(all(c("time", "value") %in% names(df)))

  x <- df$value
  n <- length(x)

  # Case m = 1: raw increments
  if (m <= 1) {
    dx <- diff(x)
    return(if (length(dx) >= 2) dx else NULL)
  }

  # Pre-averaging
  if (n <= m + 2) return(NULL)

  g <- function(u) u * (1 - u)
  w <- g((1:(m - 1)) / m)

  n_bar <- n - m
  if (n_bar < 2) return(NULL)

  barX <- vapply(
    seq_len(n_bar),
    function(i) sum(w * x[(i + 1):(i + m - 1)]),
    numeric(1)
  )

  dPA <- diff(barX)
  if (length(dPA) >= 2) dPA else NULL
}

############################################################
# 2. Multi-scale realized variation
############################################################

# Computes RV(k) using non-overlapping k-blocks
compute_multiscale_RV <- function(dPA, ks, overlap_frac = 0.5) {

  if (is.null(dPA) || length(dPA) < 2)
    return(tibble(k = ks, RV = NA_real_, n_win = 0L, step = NA_integer_))

  n <- length(dPA)
  out <- vector("list", length(ks))

  for (i in seq_along(ks)) {

    k <- ks[i]

    if (!is.numeric(k) || k <= 0 || n < (k + 1)) {
      out[[i]] <- tibble(k = k, RV = NA_real_, n_win = 0L, step = NA_integer_)
      next
    }

    step <- max(1L, floor(overlap_frac * k))
    idx_start <- seq(1, n - k + 1, by = step)

    if (length(idx_start) < 2) {
      out[[i]] <- tibble(k = k, RV = NA_real_, n_win = length(idx_start), step = step)
      next
    }

    delta_k <- vapply(
      idx_start,
      function(j) sum(dPA[j:(j + k - 1)]),
      numeric(1)
    )

    out[[i]] <- tibble(
      k     = k,
      RV    = sum(delta_k^2),
      n_win = length(idx_start),
      step  = step
    )
  }

  bind_rows(out)
}


############################################################
# 3. Log–log slope estimation
############################################################

fit_loglog_slope <- function(df) {

  df2 <- df %>% filter(!is.na(RV), RV > 0)

  if (nrow(df2) < 3)
    return(tibble(
      slope = NA_real_,
      intercept = NA_real_,
      n_ks_used = nrow(df2)
    ))

  fit <- lm(log(RV) ~ log(k), data = df2)

  tibble(
    slope     = unname(coef(fit)[2]),
    intercept = unname(coef(fit)[1]),
    n_ks_used = nrow(df2)
  )
}

############################################################
# compute_qv_signature()
#
# Compute normalized multi-scale quadratic variation
# (QV per unit time) suitable for variance signatures.
#
# INPUT:
#   df_rv : data frame with columns
#       - k        : scale
#       - RV       : raw realized variation at scale k
#       - n_dPA    : number of increments available in the window
#       - time_step: sampling interval dt (numeric scalar or column)
#
#   group_vars : character vector of grouping variables
#                (e.g. c("category","resp_relation"))
#
# OUTPUT:
#   tibble with columns:
#       group_vars, k, mean_QV_rate
#
# THEORY:
#   QV_rate(k) = RV(k) / (covered_time)
#              = RV(k) / (n_blocks * k * dt)
#
############################################################

compute_qv_signature <- function(
  df_rv,
  group_vars,
  dt
) {

  stopifnot(all(c("k", "RV", "n_dPA") %in% names(df_rv)))

  df_norm <- df_rv %>%
    mutate(
      n_blocks = floor(n_dPA / k),
      covered_time = n_blocks * k * dt,
      QV_rate = ifelse(n_blocks > 0, RV / covered_time, NA_real_)
    )

  df_norm %>%
    group_by(across(all_of(group_vars)), k) %>%
    summarise(
      mean_QV_rate = mean(QV_rate, na.rm = TRUE),
      n_used = sum(!is.na(QV_rate)),
      .groups = "drop"
    )
}
