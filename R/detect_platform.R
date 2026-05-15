#' Detect the Illumina microarray platform from probe IDs
#'
#' Identifies the most likely GPL accession for an \code{ExpressionSet} whose
#' \code{annotation()} slot is empty, by comparing its probe IDs against known
#' Illumina platform probe lists downloaded from GEO.
#'
#' @param probe_ids Character vector of Illumina probe IDs
#'   (e.g. \code{"ILMN_1234567"}).
#' @param destdir Character. Directory for GPL download cache.
#'   Default \code{tempdir()}.
#' @param threshold Numeric (0-1). Minimum fraction of \code{probe_ids} that
#'   must match a platform's probe list for a match to be declared.
#'   Default \code{0.5}.
#' @param verbose Logical. Print progress messages. Default \code{TRUE}.
#'
#' @return A length-one character string containing the detected GPL accession.
#'
#' @details
#' Candidate platforms are drawn from the built-in organism table and sorted by
#' how closely their expected probe count matches \code{length(probe_ids)}, so
#' the most likely platform is checked first. GPL tables are downloaded (and
#' cached by \code{GEOquery}) in that order; the function stops and returns as
#' soon as a platform exceeds \code{threshold}.
#'
#' If auto-detection fails, set the platform explicitly before calling
#' \code{\link{remapProbes}}:
#' \preformatted{Biobase::annotation(eset) <- "GPL10558"}
#'
#' @seealso \code{\link{remapProbes}}
#' @importFrom GEOquery getGEO Table
#' @export
detectPlatform <- function(probe_ids,
                           destdir   = tempdir(),
                           threshold = 0.5,
                           verbose   = TRUE) {
  n <- length(probe_ids)

  diffs      <- abs(.GPL_EXPECTED_PROBES - n)
  candidates <- names(sort(diffs))
  candidates <- intersect(candidates, names(.GPL_ORGANISMS))

  for (gpl_name in candidates) {
    if (verbose) message("Checking ", gpl_name, " ...")

    gpl <- tryCatch(
      GEOquery::getGEO(gpl_name, destdir = destdir),
      error = function(e) {
        if (verbose)
          message("  Could not download ", gpl_name, ": ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(gpl)) next

    tbl        <- GEOquery::Table(gpl)
    gpl_probes <- tbl[[.findIdColumn(names(tbl))]]
    score      <- sum(probe_ids %in% gpl_probes) / n

    if (verbose)
      message("  ", round(score * 100, 1), "% of probes matched")

    if (score >= threshold) {
      message("Detected platform: ", gpl_name,
              " (", round(score * 100, 1), "% overlap)")
      return(gpl_name)
    }
  }

  stop(
    "Could not identify platform from probe IDs ",
    "(no candidate exceeded the ", round(threshold * 100), "% threshold). ",
    "Set the platform explicitly with: annotation(eset) <- \"GPLxxxxx\""
  )
}

# Approximate probe counts used only to prioritise which platform to check first.
.GPL_EXPECTED_PROBES <- c(
  # Human Illumina
  GPL10558 = 47231L,
  GPL6947  = 48701L,
  GPL6884  = 48000L,
  GPL13376 = 48804L,
  GPL6104  = 22532L,
  GPL2507  = 22532L,
  GPL6883  = 24526L,
  # Human Affymetrix
  GPL570   = 54675L,
  GPL571   = 22277L,
  GPL96    = 22283L,
  GPL97    = 22645L,
  GPL3921  = 22277L,
  # Mouse Illumina
  GPL6887  = 45281L,
  GPL6885  = 24927L,
  # Mouse Affymetrix
  GPL1261  = 45101L,
  GPL339   = 22690L,
  GPL81    = 12488L
)
