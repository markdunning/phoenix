#' Re-map Illumina probe sequences to the current reference genome
#'
#' Takes an \code{\link[Biobase]{ExpressionSet}} (or list thereof) produced
#' by \code{GEOquery::getGEO()}, downloads the associated GPL platform to
#' obtain probe sequences, aligns them to a BSgenome, annotates alignments
#' with current gene symbols, and returns the ExpressionSet(s) with updated
#' featureData.
#'
#' Probe alignment and annotation results are cached on disk (keyed by GPL
#' accession, genome, and \code{max.mismatch}) so that subsequent calls for
#' datasets sharing the same platform skip the expensive mapping step.
#'
#' @param eset An \code{\link[Biobase]{ExpressionSet}}, or a list of
#'   \code{ExpressionSet} objects, as returned by \code{GEOquery::getGEO()}.
#'   The \code{annotation()} slot must contain a GPL accession.
#' @param genome A \code{\link[BSgenome]{BSgenome}} object. Defaults to
#'   \code{BSgenome.Hsapiens.UCSC.hg38} if installed.
#' @param txdb A \code{TxDb} object. Defaults to
#'   \code{TxDb.Hsapiens.UCSC.hg38.knownGene} if installed.
#' @param orgdb An \code{OrgDb} object. Defaults to \code{org.Hs.eg.db} if
#'   installed.
#' @param max.mismatch Integer. Maximum mismatches allowed per probe
#'   alignment. Default \code{2}.
#' @param destdir Character. Directory for GPL download cache.
#'   Default \code{tempdir()}.
#' @param chroms Character vector. Chromosomes to search. Defaults to
#'   standard chromosomes (no underscores) in \code{genome}.
#' @param BPPARAM A \code{\link[BiocParallel]{BiocParallelParam}} instance
#'   passed to \code{\link{mapProbes}} to control parallelism.
#' @param cache Logical. Whether to cache annotation results between calls.
#'   Default \code{TRUE}. Set to \code{FALSE} to force re-mapping.
#' @param cache.dir Character. Directory for the \code{BiocFileCache}. Defaults
#'   to the user-level cache directory for the phoenix package
#'   (\code{tools::R_user_dir("phoenix", "cache")}).
#' @param verbose Logical. Print progress messages. Default \code{FALSE}.
#'
#' @return If \code{eset} is a single \code{ExpressionSet}, returns a single
#'   \code{ExpressionSet} with phoenix annotation columns added to
#'   \code{\link[Biobase]{featureData}}. If \code{eset} is a list, returns
#'   a list of updated \code{ExpressionSet} objects.
#'
#' @seealso \code{\link{getProbeSequences}}, \code{\link{mapProbes}},
#'   \code{\link{annotateHits}}, \code{\link{updateFeatureData}},
#'   \code{\link{clearPhoenixCache}}
#'
#' @examples
#' \dontrun{
#' library(GEOquery)
#' library(BSgenome.Hsapiens.UCSC.hg38)
#' library(TxDb.Hsapiens.UCSC.hg38.knownGene)
#' library(org.Hs.eg.db)
#' library(BiocParallel)
#'
#' gse_list <- getGEO("GSE25315")
#'
#' # First call: maps probes and caches the result
#' gse_list <- remapProbes(
#'   gse_list,
#'   genome  = BSgenome.Hsapiens.UCSC.hg38,
#'   txdb    = TxDb.Hsapiens.UCSC.hg38.knownGene,
#'   orgdb   = org.Hs.eg.db,
#'   BPPARAM = MulticoreParam(),
#'   verbose = TRUE
#' )
#'
#' # Second call with another GPL10558 dataset: loads from cache instantly
#' gse2 <- getGEO("GSE12345")
#' gse2 <- remapProbes(gse2)
#'
#' eset <- gse_list[[1]]
#' head(Biobase::fData(eset)[, grep("phoenix", names(Biobase::fData(eset)))])
#' }
#'
#' @importFrom GEOquery getGEO
#' @importFrom Biobase annotation
#' @importFrom BiocFileCache BiocFileCache bfcquery bfcadd bfcrpath
#' @importFrom BiocParallel bpparam
#' @export
remapProbes <- function(eset,
                        genome       = NULL,
                        txdb         = NULL,
                        orgdb        = NULL,
                        max.mismatch = 2L,
                        destdir      = tempdir(),
                        chroms       = NULL,
                        BPPARAM      = BiocParallel::bpparam(),
                        cache        = TRUE,
                        cache.dir    = tools::R_user_dir("phoenix", "cache"),
                        verbose      = FALSE) {
  genome <- .resolveGenome(genome)
  txdb   <- .resolveTxDb(txdb)
  orgdb  <- .resolveOrgDb(orgdb)

  single <- inherits(eset, "ExpressionSet")
  gse    <- if (single) list(eset) else eset

  gpl_name <- Biobase::annotation(gse[[1L]])
  if (nchar(gpl_name) == 0L) stop("'eset' has no GPL annotation slot.")

  annotations <- .cachedAnnotations(
    gpl_name     = gpl_name,
    genome       = genome,
    txdb         = txdb,
    orgdb        = orgdb,
    max.mismatch = max.mismatch,
    destdir      = destdir,
    chroms       = chroms,
    BPPARAM      = BPPARAM,
    cache        = cache,
    cache.dir    = cache.dir,
    verbose      = verbose
  )

  if (verbose) message("Updating featureData ...")
  result <- lapply(gse, updateFeatureData, annotations = annotations)

  if (single) result[[1L]] else result
}

#' Clear the phoenix annotation cache
#'
#' Removes all cached probe annotation results from the on-disk
#' \code{BiocFileCache}.
#'
#' @param cache.dir Character. Cache directory to clear. Defaults to the same
#'   default used by \code{\link{remapProbes}}.
#'
#' @return Invisibly returns the number of records removed.
#' @importFrom BiocFileCache BiocFileCache bfcquery bfcremove
#' @export
clearPhoenixCache <- function(cache.dir = tools::R_user_dir("phoenix", "cache")) {
  bfc  <- BiocFileCache::BiocFileCache(cache.dir, ask = FALSE)
  recs <- BiocFileCache::bfcquery(bfc, "phoenix_annotation_")
  if (nrow(recs) > 0L) {
    BiocFileCache::bfcremove(bfc, recs$rid)
    message("Removed ", nrow(recs), " cached annotation(s).")
  } else {
    message("Cache is already empty.")
  }
  invisible(nrow(recs))
}

# Internal: return annotations from cache or compute them
.cachedAnnotations <- function(gpl_name, genome, txdb, orgdb,
                                max.mismatch, destdir, chroms,
                                BPPARAM, cache, cache.dir, verbose) {
  cache_key <- paste0("phoenix_annotation_",
                      gpl_name, "_",
                      gsub("[^A-Za-z0-9]", ".", genome@pkgname),
                      "_mm", max.mismatch)

  if (cache) {
    bfc  <- BiocFileCache::BiocFileCache(cache.dir, ask = FALSE)
    hits <- BiocFileCache::bfcquery(bfc, cache_key, field = "rname")

    if (nrow(hits) > 0L) {
      cached_path <- tryCatch(
        BiocFileCache::bfcrpath(bfc, hits$rid[[1L]]),
        error = function(e) NULL
      )
      if (!is.null(cached_path) && file.exists(cached_path)) {
        if (verbose) message("Loading cached annotations for ", gpl_name, " ...")
        return(readRDS(cached_path))
      }
      if (verbose) message("Stale cache entry removed for ", cache_key)
      BiocFileCache::bfcremove(bfc, hits$rid)
    }
  }

  if (verbose) message("Downloading GPL platform: ", gpl_name)
  gpl    <- GEOquery::getGEO(gpl_name, destdir = destdir)

  if (verbose) message("Extracting probe sequences ...")
  probes <- getProbeSequences(gpl)

  if (verbose) message("Mapping ", length(probes), " probes to genome ...")
  gr <- mapProbes(probes, genome,
                  max.mismatch = max.mismatch,
                  chroms       = chroms,
                  BPPARAM      = BPPARAM,
                  verbose      = verbose)

  if (verbose) message("Annotating hits ...")
  annotations <- annotateHits(gr, txdb, orgdb)

  if (cache) {
    tmp <- tempfile(fileext = ".rds")
    saveRDS(annotations, tmp)
    BiocFileCache::bfcadd(bfc, cache_key, action = "move", fpath = tmp)
    if (verbose) message("Annotations cached (key: ", cache_key, ")")
  }

  annotations
}

.resolveGenome <- function(genome) {
  if (!is.null(genome)) return(genome)
  if (requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
    return(BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38)
  }
  stop("'genome' is NULL and BSgenome.Hsapiens.UCSC.hg38 is not installed. ",
       "Please install it or supply a BSgenome object.")
}

.resolveTxDb <- function(txdb) {
  if (!is.null(txdb)) return(txdb)
  if (requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)) {
    return(TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene)
  }
  stop("'txdb' is NULL and TxDb.Hsapiens.UCSC.hg38.knownGene is not installed. ",
       "Please install it or supply a TxDb object.")
}

.resolveOrgDb <- function(orgdb) {
  if (!is.null(orgdb)) return(orgdb)
  if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    return(org.Hs.eg.db::org.Hs.eg.db)
  }
  stop("'orgdb' is NULL and org.Hs.eg.db is not installed. ",
       "Please install it or supply an OrgDb object.")
}
