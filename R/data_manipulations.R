#' Prepare PCR and sample tables from OBITools 4 outputs
#'
#' This function reads OBITools 4 output files (`ngsfilter`, reads, and MOTUs)
#' and generates a `metabarlist` object ready for downstream metabarcoding analysis.
#' It filters PCRs by a specified marker/experiment, processes plate numbers,
#' and constructs the reads, motus, and sample tables.
#'
#' @param ngsfilter_path Path to the `.ngsfilter` file containing sample and PCR metadata.
#' @param marker A character string specifying the marker or experiment to filter PCRs by.
#' @param reads_path Path to the CSV file containing read counts (output from OBITools 4).  
#'   The CSV should contain an `id` column for MOTU or sequence IDs.
#' @param motus_path Path to the CSV file containing MOTU information (output from OBITools 4).  
#'   The CSV should contain an `id` column and a `taxid` column with taxonomic annotation in the format `[scientific_name]@rank`.
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Reads the `.ngsfilter` file and filters PCRs for the specified `marker`.
#'   \item Extracts plate numbers from PCR IDs.
#'   \item Constructs a `samples` table from unique sample IDs.
#'   \item Reads the reads table and converts it to a matrix.
#'   \item Reads the MOTUs table, extracting `scientific_name` and taxonomic `rank` from the `taxid` column.
#'   \item Generates a `metabarlist` object using `metabarlist_generator`.
#'   \item Removes PCRs with zero reads.
#' }
#'
#' @return A `metabarlist` object containing at least:
#' \describe{
#'   \item{reads}{Matrix of read counts (PCRs × MOTUs).}
#'   \item{motus}{Data frame of MOTU information, including `scientific_name` and `rank`.}
#'   \item{pcrs}{Data frame of PCR metadata.}
#'   \item{samples}{Data frame of sample information.}
#' }
#'
#' @export
obi4_to_metabar <- function(ngsfilter_path, marker, reads_path, motus_path) {
  pcrs <- read_ngsfilter(ngsfilter_path, sep = "\t")
  pcrs <- pcrs %>% filter(experiment == marker) # filter by experiment.
  pcrs$plate_no <- as.numeric(str_sub(pcrs$pcr_id, -1)) # fix plate names
  rownames(pcrs) <- pcrs$pcr_id
  samples <- data.frame(row.names = unique(pcrs$sample_id)) #pcr id as rownames of sample table
  pcrs <- pcrs[, -match("pcr_id", colnames(pcrs))]
  #pcrs$sample_id <- paste0(pcrs$sample_id,  "__", "PP", pcrs$plate_no)
  
  
  # Prepare reads table (obitools 4 output)
  reads <- read.csv(reads_path)
  rownames(reads) <- reads$id
  reads <- reads %>% select(-id)
  reads <- as.matrix(reads)
  
  # Prepare motus table (obitools 4 output)
  motus <- read.csv(motus_path)
  rownames(motus) <- motus$id
  motus$scientific_name <- sub(".*\\[(.*)\\]@.*", "\\1", motus$taxid)
  motus$rank <- rank <- sub(".*@(.*)", "\\1", motus$taxid)
  metabar_lib <- metabarlist_generator(reads, motus, pcrs, samples)
  metabar_lib <- subset_metabarlist(metabar_lib, "pcrs", rowSums(metabar_lib$reads)>0) # filter out empty lines
}


