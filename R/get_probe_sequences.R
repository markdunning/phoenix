#' Extract probe sequences from a GEO platform object
#'
#' Searches the platform table for a sequence column and returns a named
#' \code{DNAStringSet} suitable for alignment with \code{\link{mapProbes}}.
#'
#' @param gpl A \code{GPL} object returned by \code{GEOquery::getGEO()}.
#'
#' @return A named \code{\link[Biostrings]{DNAStringSet}}. Names are probe IDs
#'   (the \code{ID} column of the platform table).
#'
#' @details The function searches the platform table column names (case-
#'   insensitively) for terms matching \code{sequence}, \code{probeseq}, or
#'   \code{probe_seq} and uses the first match. An error is raised if no
#'   sequence column is found.
#'
#' @examples
#' \dontrun{
#' library(GEOquery)
#' gpl <- getGEO("GPL6947")
#' probes <- getProbeSequences(gpl)
#' }
#'
#' @importFrom GEOquery Table
#' @importFrom Biostrings DNAStringSet
#' @export
getProbeSequences <- function(gpl) {
  tbl <- GEOquery::Table(gpl)

  seq_col <- .findSequenceColumn(names(tbl))
  if (is.na(seq_col)) {
    stop(
      "No probe sequence column found in GPL table. ",
      "Columns present: ", paste(names(tbl), collapse = ", ")
    )
  }

  id_col <- .findIdColumn(names(tbl))
  probe_ids <- tbl[[id_col]]
  sequences  <- tbl[[seq_col]]

  keep <- !is.na(sequences) & nchar(sequences) > 0
  if (!all(keep)) {
    message(sum(!keep), " probes removed due to missing sequences.")
  }

  seqs <- Biostrings::DNAStringSet(sequences[keep])
  names(seqs) <- probe_ids[keep]
  seqs
}

.findSequenceColumn <- function(col_names) {
  patterns <- c("^sequence$", "^probeseq$", "^probe_seq$",
                "sequence", "probeseq", "probe.seq")
  lower <- tolower(col_names)
  for (pat in patterns) {
    hit <- grep(pat, lower, value = FALSE)
    if (length(hit) > 0L) return(col_names[hit[1L]])
  }
  NA_character_
}

.findIdColumn <- function(col_names) {
  hit <- grep("^id$", tolower(col_names), value = FALSE)
  if (length(hit) > 0L) return(col_names[hit[1L]])
  col_names[1L]
}
