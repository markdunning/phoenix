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
#' @param genome A \code{\link[BSgenome]{BSgenome}} object. If \code{NULL}
#'   (default), the appropriate genome is chosen automatically based on the
#'   GPL accession: hg38 for human platforms, mm10 for mouse. Supply
#'   explicitly to override.
#' @param txdb A \code{TxDb} object. Auto-selected to match \code{genome} if
#'   \code{NULL}.
#' @param orgdb An \code{OrgDb} object. Auto-selected to match \code{genome}
#'   if \code{NULL}.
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
#' @importFrom BiocFileCache BiocFileCache bfcquery bfcremove
#' @importFrom BiocParallel bpparam
#' @export
remapProbes <- function(eset,
                        genome            = NULL,
                        txdb              = NULL,
                        orgdb             = NULL,
                        ensdb             = NULL,
                        max.mismatch      = 2L,
                        destdir           = tempdir(),
                        chroms            = NULL,
                        BPPARAM           = BiocParallel::bpparam(),
                        cache             = TRUE,
                        cache.dir         = tools::R_user_dir("phoenix", "cache"),
                        original.gene.col = NULL,
                        fetch.repeats     = TRUE,
                        verbose           = FALSE) {
  single <- inherits(eset, "ExpressionSet")
  gse    <- if (single) list(eset) else eset

  gpl_name <- Biobase::annotation(gse[[1L]])
  if (nchar(gpl_name) == 0L) {
    if (verbose) message("No GPL annotation found; attempting platform detection ...")
    gpl_name <- detectPlatform(Biobase::featureNames(gse[[1L]]),
                               destdir = destdir,
                               verbose = verbose)
    for (i in seq_along(gse))
      Biobase::annotation(gse[[i]]) <- gpl_name
  }

  organism <- .detectOrganism(gpl_name)
  genome   <- .resolveGenome(genome, organism)
  txdb     <- .resolveTxDb(txdb, organism)
  orgdb    <- .resolveOrgDb(orgdb, organism)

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

  if (!is.null(ensdb)) {
    if (verbose) message("Annotating intergenic probes with EnsDb ...")
    annotations <- .annotateIntergenicWithEnsDb(annotations, ensdb)
  }

  if (fetch.repeats) {
    repeats     <- tryCatch(
      fetchRepeatMasker(genome),
      error = function(e) {
        warning("Could not fetch RepeatMasker data: ", conditionMessage(e),
                "\nContinuing without repeat annotation.")
        NULL
      }
    )
    if (!is.null(repeats))
      annotations <- .addRepeatAnnotation(annotations, repeats)
  }

  if (verbose) message("Updating featureData ...")
  result <- lapply(gse, updateFeatureData,
                   annotations       = annotations,
                   original.gene.col = original.gene.col)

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
#' @export
clearPhoenixCache <- function(cache.dir = tools::R_user_dir("phoenix", "cache")) {
  files <- list.files(cache.dir, pattern = "^phoenix_annotation_.*\\.rds$",
                      full.names = TRUE)
  if (length(files) > 0L) {
    file.remove(files)
    message("Removed ", length(files), " cached annotation(s).")
  } else {
    message("Cache is already empty.")
  }
  invisible(length(files))
}

# Internal: return annotations from cache or compute them
.cachedAnnotations <- function(gpl_name, genome, txdb, orgdb,
                                max.mismatch, destdir, chroms,
                                BPPARAM, cache, cache.dir, verbose) {
  cache_key  <- paste0("phoenix_annotation_",
                       gpl_name, "_",
                       gsub("[^A-Za-z0-9]", ".", genome@pkgname),
                       "_mm", max.mismatch)
  cache_file <- file.path(cache.dir, paste0(cache_key, ".rds"))

  if (cache && file.exists(cache_file)) {
    if (verbose) message("Loading cached annotations for ", gpl_name, " ...")
    return(readRDS(cache_file))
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
    dir.create(cache.dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(annotations, cache_file)
    if (verbose) message("Annotations cached (key: ", cache_key, ")")
  }

  annotations
}

# GPL accession → organism lookup for common microarray platforms
.GPL_ORGANISMS <- c(
  # Human Illumina
  GPL10558 = "human", GPL6947  = "human", GPL6884  = "human",
  GPL6104  = "human", GPL2507  = "human", GPL4133  = "human",
  GPL13376 = "human", GPL6883  = "human",
  # Human Affymetrix
  GPL570   = "human", GPL571   = "human", GPL96    = "human",
  GPL97    = "human", GPL3921  = "human",
  # Mouse Illumina
  GPL6885  = "mouse", GPL6887  = "mouse",
  # Mouse Affymetrix
  GPL1261  = "mouse", GPL339   = "mouse", GPL81    = "mouse"
)

.ORGANISM_PACKAGES <- list(
  human = list(
    genome = "BSgenome.Hsapiens.UCSC.hg38",
    txdb   = "TxDb.Hsapiens.UCSC.hg38.knownGene",
    orgdb  = "org.Hs.eg.db"
  ),
  mouse = list(
    genome = "BSgenome.Mmusculus.UCSC.mm10",
    txdb   = "TxDb.Mmusculus.UCSC.mm10.knownGene",
    orgdb  = "org.Mm.eg.db"
  )
)

.detectOrganism <- function(gpl_name) {
  org <- .GPL_ORGANISMS[gpl_name]
  if (!is.na(org)) {
    message("Detected ", org, " platform (", gpl_name, ").")
    return(org)
  }
  message("Platform ", gpl_name, " not in built-in organism table; ",
          "defaulting to human. Supply genome/txdb/orgdb explicitly to override.")
  "human"
}

.resolveGenome <- function(genome, organism = "human") {
  if (!is.null(genome)) return(genome)
  pkg <- .ORGANISM_PACKAGES[[organism]]$genome
  if (requireNamespace(pkg, quietly = TRUE)) {
    message("Using ", pkg, ".")
    return(get(pkg, envir = asNamespace(pkg)))
  }
  stop("'genome' is NULL and ", pkg, " is not installed. ",
       "Install it with BiocManager::install(\"", pkg, "\") ",
       "or supply a BSgenome object directly.")
}

.resolveTxDb <- function(txdb, organism = "human") {
  if (!is.null(txdb)) return(txdb)
  pkg <- .ORGANISM_PACKAGES[[organism]]$txdb
  if (requireNamespace(pkg, quietly = TRUE)) {
    return(get(pkg, envir = asNamespace(pkg)))
  }
  stop("'txdb' is NULL and ", pkg, " is not installed. ",
       "Install it with BiocManager::install(\"", pkg, "\") ",
       "or supply a TxDb object directly.")
}

.resolveOrgDb <- function(orgdb, organism = "human") {
  if (!is.null(orgdb)) return(orgdb)
  pkg <- .ORGANISM_PACKAGES[[organism]]$orgdb
  if (requireNamespace(pkg, quietly = TRUE)) {
    return(get(pkg, envir = asNamespace(pkg)))
  }
  stop("'orgdb' is NULL and ", pkg, " is not installed. ",
       "Install it with BiocManager::install(\"", pkg, "\") ",
       "or supply an OrgDb object directly.")
}
