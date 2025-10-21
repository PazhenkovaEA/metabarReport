
#' Plot theoretical and observed composition of positive controls
#'
#' This function compares the theoretical composition of a positive control sample
#' with the observed relative abundances obtained from a metabarcoding dataset
#' (stored as a `metabarlist` object). It reads the expected composition from
#' a CSV file, filters for the selected database, calculates relative abundances
#' in the experimental data, and produces a stacked bar plot with `ggplot2`.
#'
#' @param metabarlist A `metabarlist` object containing at least the slots `reads`, `pcrs`, and `motus`.
#' @param database A character string specifying which database to use for theoretical control composition,
#'   depends on primer, e.g. Fish, Decapoda, Vertebrata).
#'   Must correspond to values in the `db` column of the `control_path` CSV file.
#' @param control_path Path to the CSV file containing the theoretical positive control composition.
#'   The file must include columns: `db`, `name` (species name), and `CP` (proportion in the control).
#'
#' @details
#' The function:
#' 1. Reads the theoretical control composition from `control_path`.
#' 2. Filters and normalizes it for the specified `database`.
#' 3. Extracts positive control samples from the `metabarlist` object.
#' 4. Computes relative abundances and merges theoretical and observed data.
#' 5. Returns a stacked bar plot showing the taxonomic composition of controls.
#'
#' The returned plot can be further customized using standard `ggplot2` functions.
#'
#' @return A `ggplot` object showing the theoretical and observed compositions of positive controls.
#'
#' @import dplyr
#' @import ggplot2
#' @import metabaR
#' @importFrom stats reorder
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' p <- graph_positive(
#'   metabarlist = my_metabarlist,
#'   database = "Decapoda",
#'   control_path = "pos_control.csv"
#' )
#' print(p)
#' }
#'
#' @export
graph_positive <- function(metabarlist, database, control_path) {
  ## get the theorical composition
  ctl_pos_theo <- read.csv(control_path, header = TRUE, stringsAsFactors = FALSE, dec = ".") %>%
    filter(db == database) %>%
    mutate(CP = as.numeric(CP)) %>%
    mutate(CP = CP / sum(CP, na.rm = TRUE)) %>%
    select(motus = name, value = CP) %>%
    mutate(control = "theoric_control",
           taxon = motus)
  
  ## get the positive control value
  ctl_pos_name <- rownames(metabarlist$pcrs[metabarlist$pcrs$type=="control" & metabarlist$pcrs$control_type=="positive",])
  
  ## remove motus which are not present in the positive control
  ctl_pos <- t(metabarlist$reads[ctl_pos_name, which(colSums(metabarlist$reads[ctl_pos_name,])>0)])
  
  ## rename motus by motus_nb_scientific_name
  rownames(ctl_pos) <- paste("motus", 1:length(rownames(ctl_pos)), metabarlist$motus[rownames(ctl_pos),"scientific_name"], sep="_")
  
  ctl_pos <- ctl_pos[!grepl("_NA", rownames(ctl_pos)), ]
  
  ## get the relative abundance
  ctl_pos <- as.matrix(sweep(ctl_pos, STATS = colSums(ctl_pos), FUN = "/", MARGIN = 2))
  
  ## build the dataframe for ggplot
  to_plot <- as.data.frame(do.call(rbind, lapply(colnames(ctl_pos), function(ctlname){ 
    return(data.frame("control"=rep(ctlname, length(names(ctl_pos[,ctlname]))), 
                      "motus"=names(ctl_pos[,ctlname]),
                      "value"= as.vector(ctl_pos[,ctlname]), 
                      "taxon"=gsub("motus_[0-9]+_", "", names(ctl_pos[,ctlname])),
                      stringsAsFactors = F))
  })))
  
  
  ## ordering the motus value to sort motus in stack barchart for experiment data
  to_plot <- to_plot[order(to_plot$control),]
  to_plot$motus <- reorder(to_plot$motus, to_plot$value)
  to_plot$motus <- factor(to_plot$motus, levels=rev(levels(to_plot$motus)))
  
  ## ordering the motus value to sort motus in stack barchart for theorical data
  theo_data <- ctl_pos_theo[,c("control", "motus", "value", "taxon")]
  theo_data$motus <- factor(theo_data$motus)
  
  ## merge experimental and theorical data
  to_plot <- rbind(theo_data, to_plot)
  ## define the control name order to keep order in x-axis
  to_plot$control <- factor(to_plot$control, levels = unique(to_plot$control))
  #plot_pal <- pal[1-length(unique(to_plot$taxon))]
  #names(plot_pal) <- sort(unique(to_plot$taxon))
  
  taxa <- levels(to_plot$taxon)
  
  p <- ggplot(to_plot, aes(x = control, y = value, fill = taxon, order = motus)) +
    geom_bar(stat = "identity") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      plot.title = element_text(hjust = 0.5)
    )
  return(p)
}

#' Visualize read and MOTU counts in control and sample PCRs
#'
#' This function summarizes and visualizes sequencing results by comparing
#' the number of reads and MOTUs across different control types.
#'
#' @param clean_data A `metabarlist`-like object containing at least two elements:
#'   \describe{
#'     \item{reads}{A matrix or data frame of read counts (PCRs as rows, MOTUs as columns).}
#'     \item{pcrs}{A data frame containing PCR metadata, including a `control_type` column.}
#'   }
#'
#'
#' @return A `ggplot` object showing boxplots of read and MOTU counts per control type.
#'
#' @import ggplot2
#' @import metabaR
#' @importFrom reshape2 melt
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' p <- graph_controls(clean_data = my_clean_metabarlist)
#' print(p)
#' }
#'
#' @export
graph_controls <- function(clean_data){
  # Compute the number of reads per pcr
  clean_data$pcrs$nb_reads <- rowSums(clean_data$reads)
  
  # Compute the number of motus per pcr
  clean_data$pcrs$nb_motus <- rowSums(clean_data$reads>0)
  check1 <- melt(clean_data$pcrs[,c("control_type", "nb_reads", "nb_motus")])
  check1[is.na(check1$control_type),"control_type"] = "sample"
  p <- ggplot(data <- check1, aes(x=control_type, y=value, color=control_type)) + 
    geom_boxplot() + theme_bw() + 
    geom_jitter(alpha=0.2) + 
    scale_color_manual(values = c("brown", "red", "cyan4","pink", "darkgreen"), na.value = "darkgrey") +
    facet_wrap(~variable, scales = "free_y") + 
    theme(axis.text.x = element_text(angle=45, h=1))
  return(p)
}

#' Plot read distributions of negative controls and samples with threshold
#'
#' This function visualizes the distribution of read counts for samples and
#' negative controls in a metabarcoding dataset. It calculates a threshold
#' based on the selected filtration type (`maximum` or `median`) of negative controls
#' and overlays it as a vertical line on the histogram.
#'
#' @param clean_data A `metabarlist`-like object containing at least `reads` and `pcrs`.  
#'   - `reads`: matrix or data frame of read counts (PCRs × MOTUs).  
#'   - `pcrs`: data frame with PCR metadata, including `type` (sample/control) and `control_type`.
#' @param filtration_type Character string specifying how to compute the negative control threshold:
#'   - `"maximum"`: use the maximum read count among negative controls.  
#'   - `"median"`: use the median read count among negative controls (ignoring zeros).  
#'   Defaults to `"maximum"`.
#'
#' @details
#' The function:
#' \enumerate{
#'   \item Separates PCRs into samples and negative controls.
#'   \item Computes total reads per PCR.
#'   \item Determines a threshold based on the `filtration_type` parameter.
#'   \item Produces a histogram of read counts for samples and negative controls,
#'         with the threshold overlaid as a red vertical line.
#' }
#'
#' @return The numeric threshold value calculated from negative controls.
#'   A histogram of reads is also printed for visual inspection.
#'
#' @import ggplot2
#' @export
graph_negative_threshold <- function(clean_data, filtration_type="maximum"){
  to_plot_sample <- data.frame("sample"=gsub("s_", "",rownames(clean_data$pcrs[clean_data$pcrs$type=="sample",])),
                               "nb_read"=rowSums(clean_data$reads[rownames(clean_data$pcrs[clean_data$pcrs$type=="sample",]),]),
                               "type"=rep("sample", length(rownames(clean_data$pcrs[clean_data$pcrs$type=="sample",]))),
                               stringsAsFactors = F)
  to_plot_ctl <- data.frame("sample"=gsub("s_", "",
                                          rownames(clean_data$pcrs[clean_data$pcrs$type=="control"& clean_data$pcrs$control_type != "positive",])),
                            "nb_read"=rowSums(clean_data$reads[rownames(clean_data$pcrs[clean_data$pcrs$type=="control" & clean_data$pcrs$control_type != "positive" ,]),]),
                            "type"=rep("control", length(rownames(clean_data$pcrs[clean_data$pcrs$type=="control"& clean_data$pcrs$control_type != "positive",]))),
                            stringsAsFactors = F)
  
  to_plot <- rbind(to_plot_sample, to_plot_ctl)
  if (filtration_type =="maximum") {
    threshold_filter <- max(rowSums(clean_data$reads[rownames(clean_data$pcrs[clean_data$pcrs$type=="control" & clean_data$pcrs$control_type != "positive" ,]),]))
  } else if (filtration_type =="median") {
    threshold_filter <- ifelse(is.na(summary(to_plot_ctl[to_plot_ctl$nb_read>0, "nb_read"])[""]), 0, summary(to_plot_ctl[to_plot_ctl$nb_read>0, "nb_read"])["Median"])
  } else {print("Unknown filtration_type argument")}
  
  p <- ggplot(to_plot, aes(x=nb_read)) + 
    facet_wrap(~type, ncol = 2) +
    geom_histogram(bins = 100, color="black", fill="white") +
    geom_vline(xintercept = threshold_filter, color = "red", size=.5)
  print(p)
  return(threshold_filter)
}

graph_motu_distribution <- function(sample_table, type ="read_count"){
  to_plot <- sample_table %>%
    as.data.frame() %>%
    tibble::rownames_to_column("sample") %>%
    pivot_longer(-sample, names_to = "motus", values_to = "value")
  to_plot <- to_plot[to_plot$value>0,]
  
  to_plot <- to_plot %>% group_by(sample) %>% mutate(prop = value/sum(value)) # add values for proportions
  
  nColor <- length(unique(to_plot$motus))
  
  myColor <- randomcoloR::distinctColorPalette(k = nColor)
  if (type == "read_count") {
    p <- ggplot(to_plot, aes(x=sample, y=value, fill=motus, order=sample))
  } else if (type == "proportion") {
    p <- ggplot(to_plot, aes(x=sample, y=prop, fill=motus, order=sample))
  } else {(print("unknown type"))}
  p <- p +
    geom_bar(stat = "identity", position = "stack") +
    #geom_hline(yintercept = stat["1st Qu."], color="red") +
    scale_y_continuous(expand = c(0,0)) +
    theme(axis.text.x=element_text(angle=90, hjust=1, size=5), 
          plot.title = element_text(hjust = 0.5)) +
    guides(fill="none") +
    scale_fill_manual(values = myColor) + 
    ggtitle("Motus distribution in sample (sample composition)")
  return(p)
}

