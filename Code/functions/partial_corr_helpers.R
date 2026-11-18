################################################
# Partial-correlation helpers
# Used by: partial correlation scripts
################################################

assemble_data <- function(fu, age_df, cov_list, calerie_df = calerie_tstats) {
  d <- calerie_df %>%
    dplyr::filter(calerie_fu_label == fu) %>%
    dplyr::distinct(refmet_standardized_name, calerie_t) %>%
    dplyr::inner_join(
      age_df %>%
        dplyr::distinct(refmet_standardized_name, external_t) %>%
        dplyr::rename(age_t = external_t),
      by = "refmet_standardized_name"
    )
  for (k in seq_along(cov_list)) {
    d <- d %>%
      dplyr::inner_join(
        cov_list[[k]] %>%
          dplyr::distinct(refmet_standardized_name, external_t) %>%
          dplyr::rename(!!paste0("cov", k) := external_t),
        by = "refmet_standardized_name"
      )
  }
  d %>% dplyr::filter(stats::complete.cases(.))
}

# Spearman partial correlation = Pearson correlation of rank residuals
partial_rank_cor <- function(x, y, Z) {
  rx <- rank(x)
  ry <- rank(y)
  RZ <- cbind(1, apply(as.matrix(Z), 2, rank))
  ex <- stats::.lm.fit(RZ, rx)$residuals
  ey <- stats::.lm.fit(RZ, ry)$residuals
  stats::cor(ex, ey)
}

partial_with_boot <- function(d, B = 1000) {
  covs <- grep("^cov", names(d), value = TRUE)
  stat <- function(dd) {
    r0 <- stats::cor(dd$calerie_t, dd$age_t, method = "spearman")
    rp <- partial_rank_cor(dd$calerie_t, dd$age_t, dd[, covs, drop = FALSE])
    c(r0 = r0, rp = rp, delta = rp - r0)
  }
  obs <- stat(d)
  bs  <- replicate(B, stat(d[sample.int(nrow(d), replace = TRUE), , drop = FALSE]))
  tibble::tibble(
    n_metabolites     = nrow(d),
    k_covariates      = length(covs),
    rho_unconditional = obs[["r0"]],
    rho_partial       = obs[["rp"]],
    delta             = obs[["delta"]],
    delta_se          = stats::sd(bs["delta", ]),
    delta_lo          = stats::quantile(bs["delta", ], 0.025, names = FALSE),
    delta_hi          = stats::quantile(bs["delta", ], 0.975, names = FALSE),
    pct_attenuation   = dplyr::if_else(
      abs(obs[["r0"]]) >= 0.1,
      100 * (1 - obs[["rp"]] / obs[["r0"]]),
      NA_real_
    )
  )
}