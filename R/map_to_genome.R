#' Map probe sequences to a reference genome
#'
#' Aligns each probe sequence against every chromosome of a \code{BSgenome}
#' object using \code{Biostrings::matchPDict} (forward + reverse complement),
#' and reports alignment coordinates, hit counts, and mismatch counts.
#' Chromosome-level work is parallelised via \code{BiocParallel}.
#'
#' @param probes A named \code{\link[Biostrings]{DNAStringSet}} of probe
#'   sequences, as returned by \code{\link{getProbeSequences}}.
#' @param genome A \code{\link[BSgenome]{BSgenome}} object (e.g.
#'   \code{BSgenome.Hsapiens.UCSC.hg38}).
#' @param max.mismatch Integer. Maximum number of mismatches allowed per
#'   alignment. Default \code{2}.
#' @param chroms Character vector of chromosome names to search. Defaults to
#'   standard chromosomes (no underscores) in \code{genome}.
#' @param BPPARAM A \code{\link[BiocParallel]{BiocParallelParam}} instance
#'   controlling parallelism. Default:
#'   \code{BiocParallel::MulticoreParam()} on Unix/macOS and
#'   \code{BiocParallel::SnowParam()} on Windows. Pass
#'   \code{BiocParallel::SerialParam()} to disable parallelism.
#' @param verbose Logical. Print progress per chromosome. Default \code{FALSE}.
#'
#' @return A \code{\link[GenomicRanges]{GRanges}} where each row is one
#'   genomic hit for a probe. Metadata columns:
#'   \describe{
#'     \item{probe_id}{Probe identifier.}
#'     \item{n_hits}{Total number of genomic locations this probe mapped to
#'       (across all chromosomes and strands).}
#'     \item{n_mismatches}{Number of mismatches for this particular hit.}
#'   }
#'   Probes with zero hits are absent from the result; use \code{n_hits == 1}
#'   to retain uniquely mapping probes.
#'
#' @details
#' Alignment is parallelised at the chromosome level: each worker receives one
#' chromosome and searches both strands. For efficiency, probes are split by
#' length and aligned with \code{\link[Biostrings]{matchPDict}} (which
#' requires a uniform-length dictionary); singleton-length groups fall back to
#' \code{\link[Biostrings]{vmatchPattern}}.
#'
#' @examples
#' \dontrun{
#' library(BSgenome.Hsapiens.UCSC.hg38)
#' library(BiocParallel)
#'
#' # Use all available cores
#' hits <- mapProbes(probes, BSgenome.Hsapiens.UCSC.hg38,
#'                   BPPARAM = MulticoreParam())
#'
#' # Single-threaded
#' hits <- mapProbes(probes, BSgenome.Hsapiens.UCSC.hg38,
#'                   BPPARAM = SerialParam())
#'
#' unique_probes <- hits[hits$n_hits == 1]
#' }
#'
#' @importFrom Biostrings matchPDict PDict reverseComplement vmatchPattern width neditAt
#' @importFrom BiocGenerics start end
#' @importFrom BSgenome seqnames
#' @importFrom BiocParallel bplapply MulticoreParam SnowParam SerialParam
#' @importFrom GenomicRanges GRanges
#' @importFrom IRanges IRanges
#' @importFrom S4Vectors Rle
#' @export
mapProbes <- function(probes, genome, max.mismatch = 2,
                      chroms  = NULL,
                      BPPARAM = BiocParallel::bpparam(),
                      verbose = FALSE) {
  if (is.null(chroms)) {
    chroms <- BSgenome::seqnames(genome)
    chroms <- chroms[!grepl("_", chroms)]
  }

  probe_ids   <- names(probes)
  rc_probes   <- Biostrings::reverseComplement(probes)

  chrom_hits <- BiocParallel::bplapply(chroms, function(chrom) {
    if (verbose) message("Searching ", chrom, " ...")
    chr_seq <- genome[[chrom]]

    fwd <- .matchAllProbes(probes,   chr_seq, max.mismatch)
    rev <- .matchAllProbes(rc_probes, chr_seq, max.mismatch)

    dfs <- list()
    if (!is.null(fwd) && nrow(fwd) > 0L)
      dfs[[1L]] <- .hitsToDataFrame(fwd, probe_ids, chrom, "+")
    if (!is.null(rev) && nrow(rev) > 0L)
      dfs[[2L]] <- .hitsToDataFrame(rev, probe_ids, chrom, "-")

    if (length(dfs) == 0L) return(NULL)
    do.call(rbind, dfs)
  }, BPPARAM = BPPARAM)

  all_hits <- do.call(rbind, chrom_hits)

  if (is.null(all_hits) || nrow(all_hits) == 0L) {
    message("No probe alignments found.")
    return(GenomicRanges::GRanges())
  }

  hit_counts      <- table(all_hits$probe_id)
  all_hits$n_hits <- as.integer(hit_counts[all_hits$probe_id])

  GenomicRanges::GRanges(
    seqnames     = S4Vectors::Rle(all_hits$chr),
    ranges       = IRanges::IRanges(start = all_hits$start, end = all_hits$end),
    strand       = all_hits$strand,
    probe_id     = all_hits$probe_id,
    n_hits       = all_hits$n_hits,
    n_mismatches = all_hits$n_mismatches
  )
}

.matchAllProbes <- function(probes, chr_seq, max.mismatch) {
  len_groups <- split(seq_along(probes), Biostrings::width(probes))

  results <- lapply(len_groups, function(idx) {
    grp <- probes[idx]
    if (length(grp) == 1L) {
      m <- Biostrings::vmatchPattern(grp[[1L]], chr_seq,
                                     max.mismatch = max.mismatch,
                                     with.indels  = FALSE)
      if (length(m) == 0L) return(NULL)
      starts <- BiocGenerics::start(m)
      mm     <- Biostrings::neditAt(grp[[1L]], chr_seq, at = starts,
                                    with.indels = FALSE)
      data.frame(
        query_idx    = idx,
        start        = starts,
        end          = BiocGenerics::end(m),
        n_mismatches = mm
      )
    } else {
      pdict <- Biostrings::PDict(grp, max.mismatch = max.mismatch)
      m     <- Biostrings::matchPDict(pdict, chr_seq, max.mismatch = max.mismatch)
      do.call(rbind, lapply(seq_along(m), function(i) {
        hits <- m[[i]]
        if (length(hits) == 0L) return(NULL)
        starts <- BiocGenerics::start(hits)
        mm     <- Biostrings::neditAt(grp[[i]], chr_seq, at = starts,
                                      with.indels = FALSE)
        data.frame(
          query_idx    = idx[i],
          start        = starts,
          end          = BiocGenerics::end(hits),
          n_mismatches = mm
        )
      }))
    }
  })

  do.call(rbind, results)
}

.hitsToDataFrame <- function(raw, probe_ids, chrom, strand_dir) {
  data.frame(
    probe_id     = probe_ids[raw$query_idx],
    chr          = chrom,
    start        = raw$start,
    end          = raw$end,
    strand       = strand_dir,
    n_mismatches = raw$n_mismatches,
    stringsAsFactors = FALSE
  )
}
