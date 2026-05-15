#' Fetch RepeatMasker regions from AnnotationHub
#'
#' Retrieves RepeatMasker annotations for a given genome from
#' \code{AnnotationHub}. The result can be passed to
#' \code{\link{annotateHits}} or \code{\link{remapProbes}} via the
#' \code{repeats} argument.
#'
#' @param genome A \code{\link[BSgenome]{BSgenome}} object (e.g.
#'   \code{BSgenome.Hsapiens.UCSC.hg38}).
#'
#' @return A \code{\link[GenomicRanges]{GRanges}} of repeat elements with
#'   metadata columns \code{repClass} (e.g. \code{"SINE"}, \code{"LINE"},
#'   \code{"DNA"}, \code{"Simple_repeat"}) and \code{repFamily}.
#'
#' @details Requires the \code{AnnotationHub} package. Results are cached
#'   locally by \code{AnnotationHub} so subsequent calls are fast.
#'   For genomes not in the built-in lookup, fetch the data manually and
#'   pass it directly via the \code{repeats} argument.
#'
#' @examples
#' \dontrun{
#' library(BSgenome.Hsapiens.UCSC.hg38)
#' repeats <- fetchRepeatMasker(BSgenome.Hsapiens.UCSC.hg38)
#' }
#'
#' @importFrom GenomicRanges mcols
#' @export
fetchRepeatMasker <- function(genome) {
  if (!requireNamespace("AnnotationHub", quietly = TRUE))
    stop("AnnotationHub is required. Install with: ",
         "BiocManager::install('AnnotationHub')")

  genome_name <- genome@pkgname
  query_terms <- switch(genome_name,
    "BSgenome.Hsapiens.UCSC.hg38" = c("RepeatMasker", "hg38"),
    "BSgenome.Mmusculus.UCSC.mm10" = c("RepeatMasker", "mm10"),
    "BSgenome.Mmusculus.UCSC.mm39" = c("RepeatMasker", "mm39"),
    stop("No RepeatMasker data known for '", genome_name, "'. ",
         "Fetch manually and pass via the 'repeats' argument.")
  )

  ah   <- AnnotationHub::AnnotationHub()
  hits <- AnnotationHub::query(ah, query_terms)
  if (length(hits) == 0L)
    stop("No RepeatMasker data found in AnnotationHub for ", genome_name)

  message("Fetching RepeatMasker annotations for ", genome_name, " ...")
  hits[[1L]]
}

# Internal: overlay repeat annotation onto an annotations data frame.
# Works from the chr/start/end/strand columns so it can be applied whether
# the annotations came fresh or from cache.
.addRepeatAnnotation <- function(annotations, repeats) {
  pos_cols <- c("chr", "start", "end", "strand")
  positions <- unique(annotations[, pos_cols, drop = FALSE])

  pos_gr <- GenomicRanges::GRanges(
    seqnames = positions$chr,
    ranges   = IRanges::IRanges(positions$start, positions$end),
    strand   = positions$strand
  )

  ol <- GenomicRanges::findOverlaps(pos_gr, repeats, ignore.strand = TRUE)

  positions$is_repeat    <- seq_len(nrow(positions)) %in% S4Vectors::queryHits(ol)
  positions$repeat_class <- NA_character_

  if (length(ol) > 0L) {
    rep_mcols <- GenomicRanges::mcols(repeats)
    class_col <- intersect(c("repClass", "class", "type"), names(rep_mcols))[1L]

    if (!is.na(class_col)) {
      first_hit <- !duplicated(S4Vectors::queryHits(ol))
      q_idx     <- S4Vectors::queryHits(ol)[first_hit]
      s_idx     <- S4Vectors::subjectHits(ol)[first_hit]
      positions$repeat_class[q_idx] <- as.character(rep_mcols[[class_col]][s_idx])
    }
  }

  merge(annotations,
        positions[, c(pos_cols, "is_repeat", "repeat_class"), drop = FALSE],
        by   = pos_cols,
        sort = FALSE)
}
