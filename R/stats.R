#' Summarize key sequencing statistics from a metabarcoding library
#'
#' This function extracts and summarizes basic statistics from a `metabarlist`-like
#' object, including the number of samples, controls, MOTUs, taxa, and read counts.
#' It provides a quick overview of sequencing results for quality control or reporting.
#' IMPORTANT: PCR replicates must be placed on the different PCR plates, not wihtin a single plate.
#'
#' @param library A `metabarlist`-like object
#' @details
#' The function computes:
#' \itemize{
#'   \item Number of unique biological samples (ignoring PCR replicates).
#'   \item Number of control samples.
#'   \item Total number of MOTUs (`nrow(motus)`).
#'   \item Number of unique taxa (`unique(scientific_name)`).
#'   \item Mean number of reads per PCR.
#'   \item Total number of reads across all PCRs.
#' }
#'
#' Replicate PCRs are identified by the pattern `"__PP[1-8]"` in `sample_id` and are collapsed
#' when counting unique samples or controls. 
#'
#' @return A one-row `data.frame` summarizing key sequencing statistics.
#'
#' @examples
#' \dontrun{
#' stats <- show_stats(library = my_metabarlist)
#' print(stats)
#' }
#'
#' @export
show_stats <- function(library){
  data.frame("number of samples" = length(unique(gsub("__PP[1-8]+", "", library$pcrs[library$pcrs$type == "sample","sample_id"]))), "number of controls" = length(unique(gsub("__PP[1-8]", "", library$pcrs[library$pcrs$type == "control","sample_id"]))),
             "number of motus" = nrow(library$motus), "number of taxa" = length(unique(library$motus$scientific_name)), "mean number of reads" = round(mean(rowSums(library$reads))), "total reads" = sum(rowSums(library$reads)))
}
