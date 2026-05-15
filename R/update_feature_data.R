#' Merge remapped probe annotations into an ExpressionSet's featureData
#'
#' Joins the annotation data frame produced by \code{\link{annotateHits}}
#' to the existing \code{\link[Biobase]{featureData}} of an
#' \code{\link[Biobase]{ExpressionSet}}, matching by probe ID (row names).
#'
#' @param eset An \code{\link[Biobase]{ExpressionSet}}.
#' @param annotations A \code{data.frame} as returned by
#'   \code{\link{annotateHits}}, with a \code{probe_id} column.
#' @param original.gene.col Character. Name of the \code{featureData} column
#'   containing the original gene symbol to compare against
#'   \code{phoenix_gene_symbol}. If \code{NULL} (default), the function
#'   searches for a column whose name contains \code{"symbol"}
#'   (case-insensitive) and uses the first match, printing a message to say
#'   which column was chosen. Set to \code{NA} to skip the comparison
#'   entirely.
#'
#' @return The input \code{ExpressionSet} with updated
#'   \code{\link[Biobase]{featureData}}. New columns added:
#'   \code{phoenix_chr}, \code{phoenix_start}, \code{phoenix_end},
#'   \code{phoenix_strand}, \code{phoenix_n_hits},
#'   \code{phoenix_n_mismatches}, \code{phoenix_probe_status},
#'   \code{phoenix_is_perfect_match}, \code{phoenix_entrez_id},
#'   \code{phoenix_gene_symbol}, \code{phoenix_ensembl_id}, and (when an
#'   original gene column is resolved) \code{phoenix_gene_changed}.
#'   Probes with no genomic alignment receive \code{phoenix_probe_status =
#'   "no_match"} and \code{NA} in all other new columns.
#'
#' @details When a probe maps to multiple genes, only the annotation for the
#'   first gene (after sorting by \code{gene_symbol}) is kept, to preserve
#'   the one-row-per-probe structure of \code{featureData}. The \code{n_hits}
#'   value still reflects the total number of genomic hits.
#'
#' @examples
#' \dontrun{
#' eset_updated <- updateFeatureData(eset, annotations)
#' head(Biobase::fData(eset_updated)[, grep("phoenix", names(Biobase::fData(eset_updated)))])
#' }
#'
#' @importFrom Biobase featureData fData pData exprs featureNames
#' @importFrom methods new
#' @export
updateFeatureData <- function(eset, annotations, original.gene.col = NULL) {
  ann <- .collapseToOneRowPerProbe(annotations)

  ann_cols <- c("chr", "start", "end", "strand",
                "n_hits", "n_mismatches",
                "probe_status", "is_perfect_match",
                "entrez_id", "gene_symbol", "ensembl_id",
                if ("is_repeat" %in% names(ann)) c("is_repeat", "repeat_class"),
                if ("ensembl_biotype" %in% names(ann)) "ensembl_biotype")
  new_cols <- setNames(
    paste0("phoenix_", ann_cols),
    ann_cols
  )

  probe_ids <- Biobase::featureNames(eset)
  matched   <- ann[match(probe_ids, ann$probe_id), ann_cols, drop = FALSE]
  rownames(matched) <- probe_ids
  names(matched) <- new_cols

  matched$phoenix_probe_status[is.na(matched$phoenix_probe_status)] <- "no_match"
  matched$phoenix_n_hits[is.na(matched$phoenix_n_hits)] <- 0L

  fd <- Biobase::fData(eset)
  fd <- fd[, !grepl("^phoenix_", names(fd)), drop = FALSE]

  orig_col <- .resolveGeneCol(fd, original.gene.col)
  if (!is.null(orig_col)) {
    orig_sym <- fd[[orig_col]]
    new_sym  <- matched$phoenix_gene_symbol
    matched$phoenix_gene_changed <-
      xor(is.na(orig_sym), is.na(new_sym)) |
      (!is.na(orig_sym) & !is.na(new_sym) & orig_sym != new_sym)
  }

  fd <- cbind(fd, matched)

  Biobase::featureData(eset) <- methods::new(
    "AnnotatedDataFrame",
    data = fd
  )
  eset
}

.resolveGeneCol <- function(fd, original.gene.col) {
  if (identical(original.gene.col, NA) || identical(original.gene.col, NA_character_))
    return(NULL)
  if (!is.null(original.gene.col)) {
    if (!original.gene.col %in% names(fd))
      stop("original.gene.col '", original.gene.col, "' not found in featureData. ",
           "Available columns: ", paste(names(fd), collapse = ", "))
    return(original.gene.col)
  }
  hit <- grep("symbol", names(fd), ignore.case = TRUE, value = TRUE)
  if (length(hit) > 0L) {
    message("Using '", hit[1L], "' as original gene symbol column for comparison. ",
            "Set original.gene.col to override, or NA to skip.")
    return(hit[1L])
  }
  NULL
}

.collapseToOneRowPerProbe <- function(annotations) {
  if (!"probe_id" %in% names(annotations)) {
    stop("annotations must have a 'probe_id' column")
  }
  dups <- duplicated(annotations$probe_id)
  if (!any(dups)) return(annotations)

  ann_sorted <- annotations[order(annotations$probe_id,
                                  annotations$n_mismatches,
                                  annotations$gene_symbol), ]
  ann_sorted[!duplicated(ann_sorted$probe_id), ]
}
