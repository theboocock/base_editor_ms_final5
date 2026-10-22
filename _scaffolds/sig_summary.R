## Significance-summary helper. Bonferroni < 0.05 is the canonical
## manuscript threshold. The `column` argument is the FDR escape hatch
## — pass column="FDR" to regenerate any count at FDR < 0.05 without
## changing the calling script otherwise.

`%||%` <- function(x, y) if (is.null(x)) y else x

#' Print and return a one-row significance summary at the chosen threshold.
#'
#' @param df         data frame containing the chosen `column` + `estimate`
#' @param label      character; printed as the header
#' @param alpha      numeric; threshold (default 0.05)
#' @param column     "bonferroni" (default) or "FDR"
#' @param direction  NULL | "depleted" | "enriched"; if not NULL also
#'                   filters by sign of `estimate`
#' @return one-row tibble: label, n, alpha, column, direction, n_sig, frac_sig
sig_summary <- function(df, label, alpha = 0.05,
                        column = "bonferroni", direction = NULL) {
  stopifnot(column %in% names(df))
  est_filter <- switch(direction %||% "any",
                       depleted = df$estimate < 0,
                       enriched = df$estimate > 0,
                       any      = rep(TRUE, nrow(df)))
  n_sig <- sum(df[[column]] < alpha & est_filter, na.rm = TRUE)
  n_use <- sum(!is.na(df[[column]]))
  cat(sprintf("\n[%s] N usable: %s%s\n", label,
              format(n_use, big.mark = ","),
              if (!is.null(direction)) paste0(" (", direction, ")") else ""))
  cat(sprintf("        %s < %.2f: %s (%.2f%%)\n",
              column, alpha, format(n_sig, big.mark = ","),
              100 * n_sig / n_use))
  tibble::tibble(label = label, n = n_use, alpha = alpha,
                 column = column,
                 direction = direction %||% "any",
                 n_sig = n_sig, frac_sig = n_sig / n_use)
}
