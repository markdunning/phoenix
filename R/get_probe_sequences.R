#' Extract probe sequences from a GEO platform object
#'
#' Searches the platform table for a sequence column and returns a named
#' \code{DNAStringSet} suitable for alignment with \code{\link{mapProbes}}.
#'
#' @param gpl A \code{GPL} object returned by \code{GEOquery::getGEO()}.
#' @param seq.col Character. Name of the column in the platform table that
#'   contains probe sequences. If \code{NULL} (default) the column is detected
#'   automatically by searching for names containing \code{sequence},
#'   \code{probeseq}, or \code{probe_seq} (case-insensitive). Override this
#'   when the heuristic picks the wrong column — inspect available columns with
#'   \code{names(GEOquery::Table(gpl))}.
#'
#' @return A named \code{\link[Biostrings]{DNAStringSet}}. Names are probe IDs
#'   (the \code{ID} column of the platform table).
#'
#' @details The function searches the platform table column names (case-
#'   insensitively) for terms matching \code{sequence}, \code{probeseq}, or
#'   \code{probe_seq} and uses the first match. Probes with missing or
#'   non-DNA sequences are dropped with a message. An error is raised if no
#'   valid sequences remain.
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
getProbeSequences <- function(gpl, seq.col = NULL) {
  tbl <- GEOquery::Table(gpl)

  if (!is.null(seq.col)) {
    if (!seq.col %in% names(tbl))
      stop("seq.col '", seq.col, "' not found. ",
           "Available columns: ", paste(names(tbl), collapse = ", "))
    seq_col <- seq.col
  } else {
    seq_col <- .findSequenceColumn(names(tbl))
    if (is.na(seq_col)) {
      stop(
        "No probe sequence column found in GPL table. ",
        "Columns present: ", paste(names(tbl), collapse = ", "), ". ",
        "Use seq.col to specify the correct column."
      )
    }
  }

  id_col    <- .findIdColumn(names(tbl))
  probe_ids <- tbl[[id_col]]
  sequences <- tbl[[seq_col]]

  keep <- !is.na(sequences) & nchar(sequences) > 0
  valid_dna <- grepl("^[ACGTNacgtnRYSWKMBDHVryswkmbdhvUu]+$", sequences)
  keep <- keep & valid_dna

  n_missing <- sum(!(!is.na(sequences) & nchar(sequences) > 0))
  n_invalid <- sum(!is.na(sequences) & nchar(sequences) > 0 & !valid_dna)
  if (n_missing > 0)
    message(n_missing, " probes removed due to missing sequences.")
  if (n_invalid > 0)
    message(n_invalid, " probes removed due to non-DNA characters in sequence",
            " (wrong column detected? column used: '", seq_col, "')")

  if (!any(keep))
    stop("No valid DNA sequences found in column '", seq_col, "'. ",
         "Specify the correct column by checking names(GEOquery::Table(gpl)).")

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
