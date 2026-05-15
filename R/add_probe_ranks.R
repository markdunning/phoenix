#' Add cross-dataset expression rank scores to an ExpressionSet
#'
#' Merges pre-computed cross-dataset expression rank scores (as produced by
#' the systematic validation workflow) into the
#' \code{\link[Biobase]{featureData}} of an
#' \code{\link[Biobase]{ExpressionSet}}. Probes that are consistently in the
#' bottom or top quantiles across many independent datasets are flagged as
#' suspect: bottom-ranking probes typically have no specific target (no
#' genomic match or intergenic), while top-ranking probes often map to
#' repetitive regions and report inflated signal.
#'
#' @param eset An \code{\link[Biobase]{ExpressionSet}}, typically after
#'   running \code{\link{remapProbes}}.
#' @param ranks A \code{data.frame} with at least a \code{probe_id} column
#'   and a column of median percentile ranks (0–1 scale). This is the
#'   \code{probe_summary} object produced by the systematic ranking workflow
#'   in the phoenix vignette.
#' @param rank.col Character. Name of the column in \code{ranks} containing
#'   the median percentile rank. Default \code{"pct_rank"}.
#' @param n.datasets.col Character or \code{NULL}. Name of the column in
#'   \code{ranks} giving the number of datasets that contributed to each
#'   probe's rank. If \code{NULL} (default) this column is not added.
#' @param low.threshold Numeric (0–1). Probes with median rank at or below
#'   this value are flagged \code{"low"}. Default \code{0.1}.
#' @param high.threshold Numeric (0–1). Probes with median rank at or above
#'   this value are flagged \code{"high"}. Default \code{0.9}.
#'
#' @return The input \code{ExpressionSet} with two new \code{featureData}
#'   columns:
#'   \describe{
#'     \item{phoenix_median_rank}{Median percentile rank (0–1) across all
#'       datasets in the reference panel. \code{NA} for probes absent from
#'       the panel.}
#'     \item{phoenix_rank_flag}{\code{"low"} (consistently bottom-quantile),
#'       \code{"high"} (consistently top-quantile), or \code{"normal"}.
#'       \code{NA} for probes absent from the panel.}
#'   }
#'   If \code{n.datasets.col} is supplied, a \code{phoenix_n_datasets} column
#'   is also added.
#'
#' @details
#' A \code{"low"} flag indicates the probe is consistently unexpressed across
#' diverse biological contexts, suggesting it has no functional genomic target.
#' A \code{"high"} flag indicates consistently elevated signal regardless of
#' biology, which is characteristic of probes mapping to highly transcribed
#' repetitive elements (e.g. Alu, L1). Both categories should be excluded from
#' downstream analysis.
#'
#' Probe IDs are matched by \code{featureNames(eset)}, which must correspond
#' to the \code{probe_id} column in \code{ranks}.
#'
#' @seealso \code{\link{remapProbes}}
#'
#' @examples
#' \dontrun{
#' # After running the systematic ranking workflow:
#' # probe_summary <- aggregate(pct_rank ~ probe_id + probe_status + n_hits,
#' #                            data = ranks_df, FUN = median)
#' # saveRDS(probe_summary, "GPL10558_probe_ranks.rds")
#'
#' probe_summary <- readRDS("GPL10558_probe_ranks.rds")
#' eset <- addProbeRanks(eset, probe_summary)
#' table(fData(eset)$phoenix_rank_flag)
#' }
#'
#' @importFrom Biobase featureNames fData featureData
#' @importFrom methods new
#' @export
addProbeRanks <- function(eset, ranks,
                           rank.col       = "pct_rank",
                           n.datasets.col = NULL,
                           low.threshold  = 0.1,
                           high.threshold = 0.9) {
  if (!"probe_id" %in% names(ranks))
    stop("'ranks' must have a 'probe_id' column.")
  if (!rank.col %in% names(ranks))
    stop("rank.col '", rank.col, "' not found in 'ranks'. ",
         "Available columns: ", paste(names(ranks), collapse = ", "))

  probe_ids    <- Biobase::featureNames(eset)
  idx          <- match(probe_ids, ranks$probe_id)
  median_rank  <- ranks[[rank.col]][idx]

  rank_flag <- ifelse(
    is.na(median_rank), NA_character_,
    ifelse(median_rank <= low.threshold,  "low",
    ifelse(median_rank >= high.threshold, "high", "normal"))
  )

  fd <- Biobase::fData(eset)
  fd$phoenix_median_rank <- median_rank
  fd$phoenix_rank_flag   <- rank_flag

  if (!is.null(n.datasets.col)) {
    if (!n.datasets.col %in% names(ranks))
      stop("n.datasets.col '", n.datasets.col, "' not found in 'ranks'.")
    fd$phoenix_n_datasets <- ranks[[n.datasets.col]][idx]
  }

  Biobase::featureData(eset) <- methods::new("AnnotatedDataFrame", data = fd)
  eset
}
