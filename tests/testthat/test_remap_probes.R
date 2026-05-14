library(testthat)
library(phoenix)
library(Biostrings)
library(GenomicRanges)
library(Biobase)

# ---- getProbeSequences -------------------------------------------------------

test_that("getProbeSequences finds Sequence column case-insensitively", {
  mock_gpl <- list(
    Table = function() data.frame(
      ID       = c("p1", "p2", "p3"),
      SEQUENCE = c("ACGT", "TTTT", "CCCC"),
      stringsAsFactors = FALSE
    )
  )
  class(mock_gpl) <- "GPL"
  GEOquery <- getNamespace("GEOquery")
  # Override Table method locally
  local_mock_table <- function(x) x$Table()
  with_mocked_bindings(
    Table = local_mock_table,
    .package = "GEOquery",
    {
      seqs <- getProbeSequences(mock_gpl)
      expect_s4_class(seqs, "DNAStringSet")
      expect_equal(length(seqs), 3L)
      expect_equal(names(seqs), c("p1", "p2", "p3"))
    }
  )
})

test_that("getProbeSequences errors when no sequence column found", {
  mock_gpl <- list(
    Table = function() data.frame(
      ID    = c("p1", "p2"),
      VALUE = c(1.0, 2.0),
      stringsAsFactors = FALSE
    )
  )
  class(mock_gpl) <- "GPL"
  with_mocked_bindings(
    Table = function(x) x$Table(),
    .package = "GEOquery",
    {
      expect_error(getProbeSequences(mock_gpl), "No probe sequence column")
    }
  )
})

test_that("getProbeSequences removes probes with missing sequences", {
  mock_gpl <- list(
    Table = function() data.frame(
      ID       = c("p1", "p2", "p3"),
      Sequence = c("ACGT", NA, ""),
      stringsAsFactors = FALSE
    )
  )
  class(mock_gpl) <- "GPL"
  with_mocked_bindings(
    Table = function(x) x$Table(),
    .package = "GEOquery",
    {
      expect_message(
        seqs <- getProbeSequences(mock_gpl),
        "2 probes removed"
      )
      expect_equal(length(seqs), 1L)
      expect_equal(names(seqs), "p1")
    }
  )
})

# ---- updateFeatureData -------------------------------------------------------

test_that("updateFeatureData adds phoenix columns to featureData", {
  m <- matrix(1:6, nrow = 3,
              dimnames = list(c("p1", "p2", "p3"), c("s1", "s2")))
  fd <- data.frame(probe_name = c("A", "B", "C"), row.names = c("p1","p2","p3"))
  eset <- ExpressionSet(
    assayData   = m,
    featureData = AnnotatedDataFrame(fd)
  )

  annotations <- data.frame(
    probe_id     = c("p1", "p2"),
    chr          = c("chr1", "chr2"),
    start        = c(100L, 200L),
    end          = c(150L, 250L),
    strand       = c("+", "-"),
    n_hits       = c(1L, 2L),
    n_mismatches = c(0L, 1L),
    entrez_id    = c("1234", "5678"),
    gene_symbol  = c("GENE1", "GENE2"),
    ensembl_id   = c("ENSG0001", "ENSG0002"),
    stringsAsFactors = FALSE
  )

  result <- updateFeatureData(eset, annotations)

  fd_out <- fData(result)
  expect_true("phoenix_gene_symbol" %in% names(fd_out))
  expect_true("phoenix_n_hits"      %in% names(fd_out))
  expect_equal(fd_out["p1", "phoenix_gene_symbol"], "GENE1")
  expect_true(is.na(fd_out["p3", "phoenix_gene_symbol"]))
})

# ---- .collapseToOneRowPerProbe -----------------------------------------------

test_that(".collapseToOneRowPerProbe keeps one row per probe", {
  ann <- data.frame(
    probe_id    = c("p1", "p1", "p2"),
    gene_symbol = c("BRCA1", "EGFR", "TP53"),
    stringsAsFactors = FALSE
  )
  collapsed <- phoenix:::.collapseToOneRowPerProbe(ann)
  expect_equal(nrow(collapsed), 2L)
  expect_equal(sort(collapsed$probe_id), c("p1", "p2"))
})
