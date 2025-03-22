#' Example Gene Count Dataset
#'
#' A small dataset containing simulated RNA-seq gene count data.
#'
#' @format A data frame with 5 rows (genes) and 5 columns (GeneID + 4 sample counts):
#' \describe{
#'   \item{GeneID}{Gene identifiers}
#'   \item{Sample1, Sample2, Sample3, Sample4}{Simulated read counts per sample}
#' }
#' @usage data(gene_counts)
#' @examples
#' data(gene_counts)
#' head(gene_counts)
"gene_counts"
