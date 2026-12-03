#' Run the ChIPseeker algorithm
#'
#' @param peaks A character vector with peaks given as "chromosome-start-end".
#' @param TxDb A `TxDb` or `EnsDb` object with the gene models used for
#'   annotation. If `NULL` (the default), `EnsDb.Hsapiens.v86` (human, hg38) is
#'   used. The chromosome names of an `EnsDb` object are converted to the UCSC
#'   style (e.g., "chr1").
#' @param annoDb The name of an `OrgDb` annotation package (such as
#'   "org.Hs.eg.db" or "org.Mm.eg.db") that is used to map gene IDs to gene
#'   symbols. It must match the organism of `TxDb`.
#'
#' @return A data frame with annonated peaks, represented as columns "peak" and
#'   "gene". Peaks from the input for which no annotation could be found are
#'   excluded.
#' @importFrom rlang .data
run_ChIPseeker <- function(peaks, TxDb = NULL, annoDb = "org.Hs.eg.db") {
  # select database for ChIPseeker
  if (is.null(TxDb))
    TxDb <- EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86
  if (inherits(TxDb, "EnsDb"))
    ensembldb::seqlevelsStyle(TxDb) <- "UCSC"

  # convert peaks to genomic ranges
  peak_ranges <-
    tibble::tibble(peaks = peaks) |>
    tidyr::separate(
      peaks,
      into = c("chr", "start", "end"),
      sep = "-"
    ) |>
    GenomicRanges::makeGRangesFromDataFrame()

  # run ChIPseeker
  peaks_annotated <- ChIPseeker::annotatePeak(
    peak_ranges,
    tssRegion = c(-3000, 3000),
    TxDb = TxDb,
    annoDb = annoDb,
    verbose = FALSE
  )

  # convert ChIPseeker results to data frame
  peaks_df <-
    peaks_annotated@anno |>
    granges_to_dataframe() |>
    tibble::as_tibble() |>
    tidyr::unite(
      .data$chr,
      .data$start,
      .data$end,
      col = "peak",
      sep = "-",
      remove = FALSE
    )

  # for each genomic range, reduce annotations to a single gene
  # by selecting the one with the smallest distance to TSS
  peaks_df |>
    dplyr::filter(!is.na(.data$SYMBOL)) |>
    dplyr::arrange(.data$SYMBOL, abs(.data$distanceToTSS)) |>
    dplyr::distinct(.data$SYMBOL, .keep_all = TRUE) |>
    dplyr::select(.data$peak, gene = .data$SYMBOL) |>
    dplyr::arrange(.data$peak)
}

#' Annotate an ATAC-seq count matrix with gene names.
#'
#' By default, peaks are annotated with human gene models (hg38). For other
#' organisms or genome builds, supply matching `TxDb` and `annoDb` arguments.
#'
#' @param mat An ATAC-seq count matrix whose rownames are genomic ranges.
#' @inheritParams run_ChIPseeker
#'
#' @return An ATAC-seq whose rownames are gene names. Rows for which no
#'   annotation could be found are removed.
#' @export
#'
#' @examples
#' \dontrun{
#' # mouse (mm10)
#' annotate_atac_peaks(
#'   atac_mat,
#'   TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene::TxDb.Mmusculus.UCSC.mm10.knownGene,
#'   annoDb = "org.Mm.eg.db"
#' )
#' }
annotate_atac_peaks <- function(mat, TxDb = NULL, annoDb = "org.Hs.eg.db") {
  # get ChIPseeker annotations from genomic ranges stored in rownames
  annotated_peaks <-
    rownames(mat) |>
    run_ChIPseeker(TxDb = TxDb, annoDb = annoDb)

  # filter count matrix so it only contains rows
  # for which an annotation was found,
  # and replace rownames with these genes
  res <- mat[annotated_peaks$peak, ]
  rownames(res) <- annotated_peaks$gene
  res
}
