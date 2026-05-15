#' Annotate genomic probe hits with gene information
#'
#' Overlaps probe alignment positions with gene models from a TxDb object and
#' maps Entrez IDs to gene symbols and Ensembl IDs via an OrgDb.
#'
#' @param hits A \code{\link[GenomicRanges]{GRanges}} returned by
#'   \code{\link{mapProbes}}, containing \code{probe_id}, \code{n_hits}, and
#'   \code{n_mismatches} metadata columns.
#' @param txdb A \code{TxDb} object (e.g.
#'   \code{TxDb.Hsapiens.UCSC.hg38.knownGene}).
#' @param orgdb An \code{OrgDb} object (e.g. \code{org.Hs.eg.db}).
#' @param repeats Optional \code{\link[GenomicRanges]{GRanges}} of repeat
#'   regions (e.g. from \code{\link{fetchRepeatMasker}}). When supplied,
#'   \code{is_repeat} and \code{repeat_class} columns are added to the
#'   result.
#'
#' @return A \code{data.frame} with one row per probe (probes mapping to
#'   multiple genes produce multiple rows). Columns:
#'   \describe{
#'     \item{probe_id}{Probe identifier.}
#'     \item{chr}{Chromosome.}
#'     \item{start}{Alignment start (1-based).}
#'     \item{end}{Alignment end.}
#'     \item{strand}{Alignment strand (\code{"+"} or \code{"-"}).}
#'     \item{n_hits}{Number of genomic locations the probe maps to.}
#'     \item{n_mismatches}{Mismatches for this alignment.}
#'     \item{probe_status}{One of \code{"exonic"} (overlaps an exon),
#'       \code{"intronic"} (within a gene body but not an exon),
#'       \code{"intergenic"} (aligns but no gene overlap), or
#'       \code{"no_match"} (no genomic alignment — set by
#'       \code{\link{updateFeatureData}}).}
#'     \item{is_perfect_match}{Logical; \code{TRUE} when \code{n_mismatches == 0}.}
#'     \item{entrez_id}{Entrez gene ID (or \code{NA} if intergenic).}
#'     \item{gene_symbol}{HGNC gene symbol (or \code{NA}).}
#'     \item{ensembl_id}{Ensembl gene ID (or \code{NA}).}
#'     \item{is_repeat}{Logical; \code{TRUE} if the alignment overlaps a
#'       RepeatMasker element. Only present when \code{repeats} is supplied.}
#'     \item{repeat_class}{RepeatMasker class of the overlapping element
#'       (e.g. \code{"SINE"}, \code{"LINE"}, \code{"Simple_repeat"}).
#'       Only present when \code{repeats} is supplied.}
#'   }
#'
#' @examples
#' \dontrun{
#' library(TxDb.Hsapiens.UCSC.hg38.knownGene)
#' library(org.Hs.eg.db)
#' ann <- annotateHits(hits,
#'                     TxDb.Hsapiens.UCSC.hg38.knownGene,
#'                     org.Hs.eg.db)
#' }
#'
#' @importFrom GenomicFeatures genes exons
#' @importFrom GenomicRanges findOverlaps mcols seqnames start end strand
#' @importFrom AnnotationDbi select keys
#' @importFrom S4Vectors queryHits subjectHits
#' @export
annotateHits <- function(hits, txdb, orgdb, repeats = NULL) {
  gene_ranges <- GenomicFeatures::genes(txdb, single.strand.genes.only = FALSE)
  exon_ranges <- GenomicFeatures::exons(txdb)

  ol      <- GenomicRanges::findOverlaps(hits, gene_ranges, ignore.strand = FALSE)
  ol_exon <- GenomicRanges::findOverlaps(hits, exon_ranges, ignore.strand = FALSE)
  exonic_idx <- unique(S4Vectors::queryHits(ol_exon))

  qi <- S4Vectors::queryHits(ol)
  hit_df <- data.frame(
    probe_id         = GenomicRanges::mcols(hits)$probe_id[qi],
    chr              = as.character(GenomicRanges::seqnames(hits))[qi],
    start            = GenomicRanges::start(hits)[qi],
    end              = GenomicRanges::end(hits)[qi],
    strand           = as.character(GenomicRanges::strand(hits))[qi],
    n_hits           = GenomicRanges::mcols(hits)$n_hits[qi],
    n_mismatches     = GenomicRanges::mcols(hits)$n_mismatches[qi],
    probe_status     = ifelse(qi %in% exonic_idx, "exonic", "intronic"),
    is_perfect_match = GenomicRanges::mcols(hits)$n_mismatches[qi] == 0L,
    entrez_id        = names(gene_ranges)[S4Vectors::subjectHits(ol)],
    stringsAsFactors = FALSE
  )

  intergenic_idx <- which(!(seq_along(hits) %in% S4Vectors::queryHits(ol)))
  if (length(intergenic_idx) > 0L) {
    ig_mm <- GenomicRanges::mcols(hits)$n_mismatches[intergenic_idx]
    intergenic_df <- data.frame(
      probe_id         = GenomicRanges::mcols(hits)$probe_id[intergenic_idx],
      chr              = as.character(GenomicRanges::seqnames(hits))[intergenic_idx],
      start            = GenomicRanges::start(hits)[intergenic_idx],
      end              = GenomicRanges::end(hits)[intergenic_idx],
      strand           = as.character(GenomicRanges::strand(hits))[intergenic_idx],
      n_hits           = GenomicRanges::mcols(hits)$n_hits[intergenic_idx],
      n_mismatches     = ig_mm,
      probe_status     = "intergenic",
      is_perfect_match = ig_mm == 0L,
      entrez_id        = NA_character_,
      stringsAsFactors = FALSE
    )
    hit_df <- rbind(hit_df, intergenic_df)
  }

  entrez_ids <- unique(na.omit(hit_df$entrez_id))
  if (length(entrez_ids) > 0L) {
    sym_map <- tryCatch(
      AnnotationDbi::select(
        orgdb,
        keys    = entrez_ids,
        keytype = "ENTREZID",
        columns = c("SYMBOL", "ENSEMBL")
      ),
      error = function(e) {
        warning("Gene symbol lookup failed: ", conditionMessage(e))
        data.frame(ENTREZID = entrez_ids, SYMBOL = NA, ENSEMBL = NA,
                   stringsAsFactors = FALSE)
      }
    )
    sym_map <- sym_map[!duplicated(sym_map$ENTREZID), ]

    hit_df$gene_symbol <- sym_map$SYMBOL[match(hit_df$entrez_id, sym_map$ENTREZID)]
    hit_df$ensembl_id  <- sym_map$ENSEMBL[match(hit_df$entrez_id, sym_map$ENTREZID)]
  } else {
    hit_df$gene_symbol <- NA_character_
    hit_df$ensembl_id  <- NA_character_
  }

  hit_df <- hit_df[order(hit_df$probe_id), ]

  if (!is.null(repeats))
    hit_df <- .addRepeatAnnotation(hit_df, repeats)

  hit_df
}

# Adds ensembl_biotype to all probes via EnsDb coordinate overlap.
# For intergenic probes that gain an Ensembl hit, gene_symbol and ensembl_id
# are also filled in. Non-intergenic probes keep their knownGene annotation.
.annotateIntergenicWithEnsDb <- function(annotations, ensdb) {
  annotations$ensembl_biotype <- NA_character_

  has_coords <- !is.na(annotations$chr)
  if (!any(has_coords)) return(annotations)

  GenomeInfoDb::seqlevelsStyle(ensdb) <- "UCSC"
  ens_genes <- GenomicFeatures::genes(ensdb)

  probe_gr <- GenomicRanges::GRanges(
    seqnames = annotations$chr[has_coords],
    ranges   = IRanges::IRanges(annotations$start[has_coords],
                                annotations$end[has_coords]),
    strand   = annotations$strand[has_coords]
  )

  ol <- GenomicRanges::findOverlaps(probe_gr, ens_genes, ignore.strand = FALSE)
  if (length(ol) == 0L) return(annotations)

  qi <- S4Vectors::queryHits(ol)
  si <- S4Vectors::subjectHits(ol)

  ens_df <- data.frame(
    qi        = qi,
    ens_id    = names(ens_genes)[si],
    gene_name = GenomicRanges::mcols(ens_genes)$gene_name[si],
    biotype   = GenomicRanges::mcols(ens_genes)$gene_biotype[si],
    stringsAsFactors = FALSE
  )
  ens_df <- ens_df[order(ens_df$qi, ens_df$gene_name), ]
  ens_df <- ens_df[!duplicated(ens_df$qi), ]

  all_idx <- which(has_coords)
  target  <- all_idx[ens_df$qi]

  annotations$ensembl_biotype[target] <- ens_df$biotype

  ig_mask <- annotations$probe_status[target] == "intergenic"
  if (any(ig_mask)) {
    ig_target <- target[ig_mask]
    ig_rows   <- which(ig_mask)
    annotations$gene_symbol[ig_target] <- ens_df$gene_name[ig_rows]
    annotations$ensembl_id[ig_target]  <- ens_df$ens_id[ig_rows]
  }

  annotations
}
