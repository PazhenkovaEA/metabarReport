#' Converts metabarlist to table
#'
#' @param mb metabarlist
#'
#' @returns Table 
#' @export
metabar_to_long_table <- function(mb) {
  
  reads_long <- mb$reads %>%
    as.data.frame() %>%
    tibble::rownames_to_column(var = "pcr_id") %>%
    pivot_longer(
      cols = -pcr_id,
      names_to = "MOTU_id",
      values_to = "read_count"
    ) %>%
    filter(read_count > 0)  # Keep only non-zero reads
  
  # Join with 'pcrs' to get sample_id and experiment
  reads_with_pcrs <- reads_long %>%
    left_join(mb$pcrs %>% tibble::rownames_to_column(var = "pcr_id"), by = "pcr_id")
  
  # Join with 'motus' to get taxonomic information
  final_df <- reads_with_pcrs %>%
    left_join(mb$motus %>% tibble::rownames_to_column(var = "MOTU_id"), by = "MOTU_id")
  
  # Select and reorder relevant columns
  output_df <- final_df %>%
    select(
      sample_id,
      experiment,
      scientific_name,
      taxonomic_path,
      rank,
      family_name,
      #genus_name,
      MOTU_id,
      read_count,
      sequence
    )
}

motus_reads_count_table_full <- function(mtbl){
  samples <- aggregate_pcrs(mtbl)
  
  out <- data.frame("motus"=colnames(samples$reads),
                    "scientific_name"=samples$motus[colnames(samples$reads), "scientific_name"],
                    "family"=samples$motus$family_name,
                    "rank"=samples$motus[colnames(samples$reads), "rank"],
                    "best_identity"=samples$motus[colnames(samples$reads),"best_identity"],
                    "species_list" = samples$motus[colnames(samples$reads), "species_list:db_Vert01"],
                    "Read_count_total"=colSums(samples$reads),
                    "Read_count_proportion" = paste0(as.character(round((colSums(samples$reads)/sum(colSums(samples$reads)))*100,3)), "%"),
                    "sequence"=samples$motus$sequence,
                    row.names = NULL)
  samples$reads[samples$reads>0] <- 1
  out$Number_of_occurences <- colSums(samples$reads)
  out$FO <- paste0(as.character(round((colSums(samples$reads)/nrow(samples$reads))*100,3)), "%")
  DT::datatable(out[order(out$Read_count_total, decreasing = T),],
                rownames=FALSE,
                extensions = 'Buttons',
                options = list(dom = 'Bfrtip',
                               buttons = c('excel', "csv"),
                               autoWidth = TRUE,
                               scrollX=400))
}


PA_map <- function( sample_vert, all_sample, categories=NULL){
  
  if(!is.null(categories)){
    title <-  paste("group by", categories)
    sample_vert$motus[is.na(sample_vert$motus[, categories]), categories] <- "unknown_verts"
    sn_vert <- aggregate_motus(sample_vert, groups = sample_vert$motus[,categories])
  }
  else{
    title <- ""
    categories <- "motus"
    sn_vert <- aggregate_motus(sample_vert, 
                               groups = paste("motus", 
                                              1:length(rownames(sample_vert$motus)), 
                                              paste(sample_vert$motus[, "scientific_name"], 
                                                    "(", sample_vert$motus[, "rank"],")", 
                                                    sep = ""), sep="_"))
  }
  
  mis_smpl_vert <- all_sample[!all_sample %in% rownames(sn_vert$reads)]
  sn_vert$reads <- as.data.frame(sn_vert$reads)
  sn_vert$reads[mis_smpl_vert,] <- 0
  sn_vert$reads[sn_vert$reads>0] <- 1
  
  mat <- data.frame(t(sn_vert$reads[all_sample,]), stringsAsFactors = F)
  
  mat[, "class"] <- rep("verts", dim(sn_vert$reads)[2])
  mat[,"categories"] <- rownames(mat)
  rownames(mat) <-  NULL
  
  to_plot <- melt(mat, id.vars = c("categories", "class"))
  taxsum <- rowsum(to_plot[, "value"], group = to_plot$categories)
  taxsum <- taxsum[order(taxsum, decreasing = T),, drop=F]
  to_plot$categories <- factor(to_plot$categories, levels = rownames(taxsum))
  
  taxsum <- rowsum(to_plot[, "value"], group = to_plot$variable)
  taxsum <- taxsum[order(taxsum, decreasing = T),, drop=F]
  to_plot$variable <- factor(to_plot$variable, levels = rownames(taxsum))
  
  
  ggplot(to_plot, 
         aes(categories, variable, fill = class, alpha = value)) + 
    geom_tile(colour = "gray50", height = 30, width = 2) +
    #scale_fill_manual(values=c("#F8766D"), name= "Primer targets") +
    ylab("samples") +
    xlab(categories) +
    scale_alpha_identity(guide = "none") +
    coord_equal(expand = 0) +
    theme_bw() +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(angle = 60, hjust = 1, size=10),
          axis.text.y = element_text(size=5),
          plot.title = element_text(hjust = 0.5)) 
  #ggtitle(paste("Presence/absence map in samples for motus", title))
}

PA_matrix <- function(sample_vert, all_sample, categories=NULL){
  
  if(!is.null(categories)){
    title <-  paste("group by", categories)
    sample_vert$motus[is.na(sample_vert$motus[, categories]), categories] <- "unknown_verts"
    sn_vert <- aggregate_motus(sample_vert, groups = sample_vert$motus[,categories])
  }
  else{
    title <- ""
    categories <- "motus"
    sn_vert <- aggregate_motus(sample_vert, 
                               groups = paste("motus", 
                                              1:length(rownames(sample_vert$motus)), 
                                              paste(sample_vert$motus[, "scientific_name"], 
                                                    "(", sample_vert$motus[, "rank"],")", 
                                                    sep = ""), sep="_"))
  }
  
  mis_smpl_vert <- all_sample[!all_sample %in% rownames(sn_vert$reads)]
  sn_vert$reads <- as.data.frame(sn_vert$reads)
  sn_vert$reads[mis_smpl_vert,] <- 0
  
  mat <- data.frame(t(sn_vert$reads[all_sample,]), stringsAsFactors = F)
  return(mat)}





motus_occurence_table <- function(mtbl){
  motus <- mtbl$reads
  motus_occur <- as.data.frame(apply(motus, 2, function(col){
    col[col>0] <- gsub("_PP[1-4]", "", names(col[col>0]))
    col
  }))
  
  freq <- do.call(rbind, lapply(colnames(motus_occur), function(coln){
    col <- motus_occur[,coln]
    occur <- table(col)[table(col)<5]
    data.frame(motus=rep(coln,length(names(occur))),
               scientific_name=rep(mtbl$motus[coln, "scientific_name"],
                                   length(names(occur))),
               samples=names(occur), 
               occurence=as.vector(occur))
  }))
  
  out <- data.frame("motus"=unique(freq$motus),
                    "scientific_name"=mtbl$motus[unique(freq$motus), "scientific_name"],
                    "rank"=mtbl$motus[unique(freq$motus), "rank"],
                    "best_identity"=mtbl$motus[unique(freq$motus), grepl("best_identity:", colnames(mtbl$motus))],
                    "species_list"=mtbl$motus[unique(freq$motus), grepl("species_list", colnames(mtbl$motus))],
                    "observe_in_one_replicate"=as.vector(table(freq[freq$occurence==1, "motus"])), 
                    "observe_in_two_replicates"=as.vector(table(freq[freq$occurence==2, "motus"])),
                    "observe_in_three_replicates"=as.vector(table(freq[freq$occurence==3, "motus"])),
                    "observe_in_four_replicates"=as.vector(table(freq[freq$occurence==4, "motus"])),
                    "nb_reads_total"=colSums(motus[,as.character(unique(freq$motus))]), 
                    "sequence"=mtbl$motus[unique(freq$motus), "sequence"],
                    row.names = NULL)
  
  DT::datatable(out[order(out$nb_reads_total, decreasing = T),],
                rownames=FALSE,
                extensions = 'Buttons',
                options = list(dom = 'Bfrtip',
                               buttons = c('excel', "csv"),
                               autoWidth = TRUE,
                               scrollX=400))
}

#piechart by read number
rank_piechart <- function(mtbl, title="", rank_levels=NULL){
  samples<- aggregate_pcrs(mtbl)
  samples$reads[samples$reads>0] <- 1
  piechart_data <- aggregate_motus(samples, groups = samples$motus[, "rank"])
  piechart_data <- samples$motus %>% group_by(rank) %>% summarise(count = sum(count))
  
  to_plot <- data.frame("rank"=piechart_data$rank,
                        "value"=piechart_data$count/sum(piechart_data$count),
                        "plot"="all (unfiltered)",
                        stringsAsFactors = F)
  
  filtered_samples <- subset_metabarlist(samples, "motus", 
                                         colSums(samples$reads)/sum(colSums(samples$reads))>=0.01)
  piechart_data <- filtered_samples$motus %>% group_by(rank) %>% summarise(count = sum(count))
  
  to_plot <- rbind(to_plot, 
                   data.frame("rank"=piechart_data$rank,
                              "value"=piechart_data$count/sum(piechart_data$count),
                              "plot"="filter with abundance >=1%",
                              stringsAsFactors = F))
  
  filtered_samples <- subset_metabarlist(samples, "motus", as.numeric(vert$motus$best_identity) == 1)
  piechart_data <- filtered_samples$motus %>% group_by(rank) %>% summarise(count = sum(count))
  
  to_plot <- rbind(to_plot, 
                   data.frame("rank"=piechart_data$rank,
                              "value"=piechart_data$count/sum(piechart_data$count),
                              "plot"="filter with best identity == 1",
                              stringsAsFactors = F))
  
  
  if (is.null(rank_levels)){
    to_plot$rank <- factor(to_plot$rank, levels=sort(unique(to_plot$rank)))
  }
  else{
    to_plot$rank <- factor(to_plot$rank, levels=rank_levels)
  }
  
  ggplot(to_plot, aes(x="", y=value, fill=rank)) + 
    geom_bar(stat = "identity") +
    #geom_text(aes(y=value, label = scales::percent(value, accuracy = 0.1)), size=5) +
    coord_polar("y", start=0) +
    facet_wrap(~plot, ncol=2) +
    theme(plot.title = element_text(hjust = 0.5),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          axis.title = element_blank(),
          panel.grid  = element_blank()) +
    ggtitle(title) +  
    geom_text_repel(aes(label = scales::percent(value, accuracy = 0.1)),
                    position = position_fill(vjust = 0.5), 
                    show.legend = FALSE)
}


#table by read_number
rank_table <- function(mtbl){
  samples <- aggregate_pcrs(mtbl)
  # samples$reads[samples$reads>0] <- 1
  # stat_data <- aggregate_motus(samples, groups = samples$motus[, "rank"])
  stat_data <- samples$motus %>% group_by(rank) %>% summarise(count = sum(count))
  
  out <- data.frame("rank"=stat_data$rank,
                    "count"=stat_data$count,
                    "percentage"=scales::percent(stat_data$count/sum(stat_data$count), 
                                                 accuracy = 0.01),
                    stringsAsFactors = F)
  out$rank <- factor(out$rank, levels=c("superkingdom", "clade", "subclass", 
                                        "order", "family", "subfamily", "tribe", 
                                        "subtribe", "genus", "subgenus","section", 
                                        "species group", "species", "no rank"))
  out <- out[order(out$rank),]
  
  DT::datatable(out,
                rownames=FALSE,
                extensions = 'Buttons',
                options = list(dom = 'Bfrtip',
                               buttons = c('excel', "csv"),
                               scrollX=400))
}

# barplot by read count 

barplot_distrib <- function(mtbl, categorie=NULL, title=""){
  samples <- aggregate_pcrs(mtbl)
  samples$motus$scientific_name <- paste(samples$motus$scientific_name,
                                         " (", samples$motus$rank,")", sep="")
  if(is.null(categorie)){
    categorie <- "motus"
    barplot_data <- aggregate_motus(samples, 
                                    groups = paste("motus", 
                                                   1:length(rownames(samples$motus)),
                                                   samples$motus$scientific_name,
                                                   sep="_"))
  }else{
    samples$motus[is.na(samples$motus[, categorie]), categorie] <- paste("unknown", categorie, sep="_") 
    barplot_data <- aggregate_motus(samples, groups = samples$motus[, categorie])
  }
  
  to_plot <- data.frame("taxon"=names(colSums(barplot_data$reads)),
                        "value"=as.vector(colSums(barplot_data$reads)), 
                        stringsAsFactors = F)
  ggplot(to_plot, aes(x=reorder(taxon, value), y=value, order=sort(value))) + 
    geom_bar(stat = "identity") +
    xlab(categorie) +
    ylab("number of reads") +
    scale_y_continuous(expand = c(0,0)) +
    coord_flip() +
    theme(plot.title = element_text(hjust = 0.5)) +
    ggtitle(title)
}

# piechart by read count

piechart_distrib <- function(mtbl, categorie=NULL, title="", occurence=FALSE){
  samples <- aggregate_pcrs(mtbl)
  samples$motus$scientific_name <- paste(samples$motus$scientific_name,
                                         " (", samples$motus$rank,")", sep="")
  if(is.null(categorie)){
    categorie <- "motus"
    barplot_data <- aggregate_motus(samples, 
                                    groups = paste("motus", 
                                                   1:length(rownames(samples$motus)),
                                                   samples$motus$scientific_name,
                                                   sep="_"))
  } else{
    samples$motus[is.na(samples$motus[, categorie]), categorie] <- paste("unknown", categorie, sep="_") 
    barplot_data <- aggregate_motus(samples, groups = samples$motus[, categorie])
  }
  
  
  to_plot <- data.frame("taxon"=names(colSums(barplot_data$reads)),
                        "value"=as.vector(colSums(barplot_data$reads)/sum(barplot_data$reads)), 
                        stringsAsFactors = F)
  
  # low_abund <- c("categorie"=paste(categorie, "under_1%", sep="_"), "value"=sum(as.numeric(to_plot[to_plot$value<0.01, "value"])))
  # to_plot <- to_plot[to_plot$value>=0.01,]
  # to_plot <- rbind(to_plot, low_abund)
  to_plot$value <- as.numeric(to_plot$value)
  to_plot$taxon <- factor(to_plot$taxon, 
                          levels= to_plot$taxon[order(to_plot$value, decreasing = T)])
  
  ggplot(to_plot, aes(x="", fill=taxon)) +
    geom_bar(aes(y=value), width = 1, stat = "identity") +
    geom_text(aes(y=value, label = scales::percent(value, accuracy = 0.1)), 
              position = position_stack(vjust = 0.5), size=ifelse(to_plot$value<0.01, 0, 4)) +
    ylab("percent") +
    coord_polar("y", start=0) +
    theme(axis.text = element_blank(),
          axis.ticks = element_blank(),
          axis.title = element_blank(),
          panel.grid  = element_blank(),
          plot.title = element_text(hjust = 0.5)) +
    guides(fill=guide_legend(title=categorie)) +
    ggtitle(title)
}

motus_distrib_samples <- function(mtbl, categorie=NULL, title="", color_pal=NULL){
  samples <- aggregate_pcrs(mtbl)
  samples$motus$scientific_name <- paste(samples$motus$scientific_name,
                                         " (", samples$motus$rank,")", sep="")
  
  if(is.null(categorie)){
    categorie <- "scientific_name"
    samples <- aggregate_motus(samples, 
                               groups = paste(1:length(rownames(samples$motus)),
                                              samples$motus$scientific_name,
                                              sep="_"))
  }
  else{
    cat_tax <- categorie
    samples$motus[is.na(samples$motus[, categorie]), categorie] <- paste("unknown", categorie, sep="_") 
    samples <- aggregate_motus(samples, groups = samples$motus[, categorie])
  }
  
  samples$reads <-  as.matrix(sweep(samples$reads, STATS = rowSums(samples$reads), FUN = "/", MARGIN = 1))
  
  to_plot <- as.data.frame(do.call(rbind, lapply(rownames(samples$reads), function(samplename){ 
    data.frame("sample"=rep(samplename, length(samples$reads[samplename, ])),
               "taxon"=samples$motus[colnames(samples$reads[samplename,, drop=F]), 
                                     categorie],
               "value"=as.vector(t(samples$reads)[,samplename]), stringsAsFactors = F)
  })))
  
  to_plot <- to_plot[to_plot$value>0,]
  
  ggplot(to_plot[to_plot$value>0,], aes(x=sample, y=value, fill=taxon, 
                                        order=sample)) + 
    geom_bar(stat = "identity", position = "stack", colour="black") +
    ylab("relative abundance") +
    scale_y_continuous(expand = c(0,0), limits = c(0, 1)) +
    theme(axis.text.y = element_text(size=12), 
          axis.text.x = element_text(size=12),
          plot.title = element_text(hjust = 0.5,size=12),
          legend.text = element_text(size = 10)) +
    coord_flip() +
    guides(fill=guide_legend(title=categorie, ncol=1)) +
    ggtitle(title)
}

table_seq_count <- function(mtbl, categorie=NULL){
  samples <- aggregate_pcrs(mtbl)
  
  if(is.null(categorie)){
    categorie <- "motus"
    samples$motus[, "motus"] <- paste("motus", 
                                      1:length(rownames(samples$motus)),
                                      samples$motus$scientific_name,
                                      sep="_")
    motus_count <- 1
  }
  else{
    samples$motus[is.na(samples$motus[, categorie]), categorie] <- paste("unknown", categorie, sep="_")
    motus_count <- table(samples$motus[, categorie])
  }
  
  samples <- aggregate_motus(samples, groups = samples$motus[, categorie])
  
  out <- t(samples$reads)[order(colSums(samples$reads), decreasing = T),]
  out <- cbind(categorie=samples$motus[rownames(out), categorie],
               motus_count=motus_count[rownames(out)],
               total=rowSums(out),
               out)
  colnames(out) <- gsub("categorie", categorie, colnames(out))
  DT::datatable(out,
                rownames = FALSE,
                extensions = 'Buttons',
                options = list(dom = 'Bfrtip',
                               buttons = c('excel', "csv"),
                               autoWidth = TRUE,
                               scrollX=400))
}

table_relat_abund <- function(mtbl, categorie=NULL){
  samples <- aggregate_pcrs(mtbl)
  
  if(is.null(categorie)){
    categorie <- "motus"
    samples$motus[, "motus"] <- paste("motus", 
                                      1:length(rownames(samples$motus)),
                                      samples$motus$scientific_name,
                                      sep="_")
    motus_count <- 1
  }
  else{
    samples$motus[is.na(samples$motus[, categorie]), categorie] <- paste("unknown", categorie, sep="_")
    motus_count <- table(samples$motus[, categorie])/sum(table(samples$motus[, categorie]))
  }
  
  samples <- aggregate_motus(samples, groups = samples$motus[, categorie])
  samples$reads <-  as.matrix(sweep(samples$reads, STATS = rowSums(samples$reads), FUN = "/", MARGIN = 1))
  
  out <- t(samples$reads)[order(colSums(samples$reads), decreasing = T),]
  out <- cbind(categorie=samples$motus[rownames(out), categorie],
               "motus_distribution"=scales::percent(as.vector(motus_count[rownames(out)]), 
                                                    accuracy = 0.1),
               out)
  colnames(out) <- gsub("categorie", categorie, colnames(out))
  DT::datatable(out,
                rownames = FALSE,
                extensions = 'Buttons',
                options = list(dom = 'Bfrtip',
                               buttons = c('excel', "csv"),
                               autoWidth = TRUE,
                               scrollX=400))
}


abund <- function(mtbl, categorie=NULL) {
  samples <- aggregate_pcrs(mtbl)
  
  if(is.null(categorie)){
    categorie <- "motus"
    samples$motus[, "motus"] <- paste("motus", 
                                      1:length(rownames(samples$motus)),
                                      samples$motus$scientific_name,
                                      sep="_")
    motus_count <- 1
  }
  else{
    samples$motus[is.na(samples$motus[, categorie]), categorie] <- "unknown"
    motus_count <- table(samples$motus[, categorie])/sum(table(samples$motus[, categorie]))
  }
  
  samples <- aggregate_motus(samples, groups = samples$motus[, categorie])
  samples$reads <-  as.matrix(sweep(samples$reads, STATS = rowSums(samples$reads), FUN = "/", MARGIN = 1))
  
  out <- t(samples$reads)[order(colSums(samples$reads), decreasing = T),]
  out <- cbind(categorie=samples$motus[rownames(out), categorie],
               "motus_distribution"=scales::percent(as.vector(motus_count[rownames(out)]), 
                                                    accuracy = 0.1),
               out)
  colnames(out) <- gsub("categorie", categorie, colnames(out))
  return(out)
}

barplot_distrib_occur <- function(mtbl, categorie = NULL, title = "") {
  
  # 1) get your raw samples + motus table
  samples <- aggregate_pcrs(mtbl)
  samples$motus$scientific_name <- paste0(
    samples$motus$scientific_name,
    " (", samples$motus$rank, ")"
  )
  
  # 2) decide category labels (one per column of reads)
  if (is.null(categorie)) {
    categorie <- "motus"
    groups <- paste0(
      "motus_",
      seq_len(nrow(samples$motus)),
      "_",
      samples$motus$scientific_name
    )
  } else {
    # fill NAs and use that column
    samples$motus[[categorie]][is.na(samples$motus[[categorie]])] <- "unknown"
    groups <- samples$motus[[categorie]]
  }
  
  # 3) presence/absence
  reads_pa <- (samples$reads > 0) * 1    # still samples × motus
  
  # 4) collapse columns by category (sum the 0/1s per sample)
  #    we use base::rowsum on the transposed matrix:
  reads_by_cat <- t(rowsum(t(reads_pa), group = groups))
  #   -> now you have a matrix: samples × unique(categories)
  
  # 5) convert back to presence/absence per sample:
  reads_by_cat[reads_by_cat > 1] <- 1
  
  # 6) count in how many samples each category occurs:
  counts <- colSums(reads_by_cat)        # one count per category
  
  # prepare plot data
  to_plot <- data.frame(
    taxon = names(counts),
    value = as.numeric(counts),
    stringsAsFactors = FALSE
  )
  
  # 7) factor-level ordering for descending bars
  to_plot$taxon <- factor(
    to_plot$taxon,
    levels = to_plot$taxon[order(to_plot$value, decreasing = FALSE)]
  )
  
  # 8) plot
  ggplot(to_plot, aes(x = taxon, y = value)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_y_continuous(expand = c(0, 0)) +
    labs(
      x = categorie,
      y = "Number of samples",
      title = title
    ) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}

motus_occurence_samples_table <- function(mtbl){
  samples <- aggregate_pcrs(mtbl)
  reads <- samples$reads
  samples$reads[samples$reads>0] <- 1
  
  out <- data.frame("motus"=colnames(samples$reads),
                    "scientific_name"=samples$motus[colnames(samples$reads), "scientific_name"],
                    "rank"=samples$motus[colnames(samples$reads), "rank"],
                    "best_identity"=samples$motus[colnames(samples$reads), grepl("best_identity:", colnames(mtbl$motus))],
                    "species_list"=samples$motus[colnames(samples$reads), grepl("species_list", colnames(mtbl$motus))],
                    "nb_occurence"= colSums(samples$reads),
                    "perc_occurence"= scales::percent(colSums(samples$reads)/sum(colSums(samples$reads)), accuracy = 0.1),
                    "nb_total_reads"=colSums(reads),
                    "perc_total_reads"= scales::percent(colSums(reads)/sum(colSums(reads)), accuracy = 0.1),
                    "sequence"=samples$motus[colnames(samples$reads), "sequence"],
                    row.names = NULL)
  
  DT::datatable(out[order(out$nb_occurence, decreasing = T),],
                rownames=FALSE,
                extensions = 'Buttons',
                options = list(dom = 'Bfrtip',
                               buttons = c('excel', "csv"),
                               autoWidth = TRUE,
                               scrollX=400))
}


motus_reads_count_table <- function(mtbl){
  samples <- aggregate_pcrs(mtbl)
  
  out <- data.frame("motus"=colnames(samples$reads),
                    "scientific_name"=samples$motus[colnames(samples$reads), "scientific_name"],
                    "rank"=samples$motus[colnames(samples$reads), "rank"],
                    "best_identity"=samples$motus[colnames(samples$reads), "best_identity"],
                    "species_list"=samples$motus[colnames(samples$reads), grepl("species_list", colnames(mtbl$motus))],
                    "count_total"=colSums(samples$reads),
                    t(samples$reads),
                    "sequence"=samples$motus[colnames(samples$reads), "sequence"],
                    row.names = NULL)
  
  DT::datatable(out[order(out$count_total, decreasing = T),],
                rownames=FALSE,
                extensions = 'Buttons',
                options = list(dom = 'Bfrtip',
                               buttons = c('excel', "csv"),
                               autoWidth = TRUE,
                               scrollX=400))
}


motus_occurence_count_table <- function(mtbl){
  samples <- aggregate_pcrs(mtbl)
  samples$reads[samples$reads>0] <- 1
  
  out <- data.frame("motus"=colnames(samples$reads),
                    "scientific_name"=samples$motus[colnames(samples$reads), "scientific_name"],
                    "rank"=samples$motus[colnames(samples$reads), "rank"],
                    "best_identity"=samples$motus[colnames(samples$reads), grepl("best_identity:", colnames(mtbl$motus))],
                    "species_list"=samples$motus[colnames(samples$reads), grepl("species_list", colnames(mtbl$motus))],
                    "count_total"=colSums(samples$reads),
                    t(samples$reads),
                    "sequence"=samples$motus[colnames(samples$reads), "sequence"],
                    row.names = NULL)
  
  DT::datatable(out[order(out$count_total, decreasing = T),],
                rownames=FALSE,
                extensions = 'Buttons',
                options = list(dom = 'Bfrtip',
                               buttons = c('excel', "csv"),
                               autoWidth = TRUE,
                               scrollX=400))
}



aggregate_motus <- function (metabarlist, groups = NULL, FUN = FUN_agg_motus_sum) 
{
  if (suppressWarnings(check_metabarlist(metabarlist))) {
    if (is.null(groups)) {
      stop("attribute `groups` is missing and should be provided")
    }
    if (any(is.na(groups))) {
      groups[is.na(groups)] = "NA"
    }
    reads.out <- FUN(metabarlist, groups)
    motus.out <- do.call("rbind", lapply(colnames(reads.out), 
                                         function(x) {
                                           sub <- metabarlist$motus[groups == x, ]
                                           sub.count <- colSums(metabarlist$reads[, groups == 
                                                                                    x, drop = F])
                                           sub[which.max(sub.count), ]
                                         }))
    rownames(motus.out) <- colnames(reads.out)
    pcrs.out <- metabarlist$pcrs[rownames(reads.out), ]
    sample.out <-metabarlist$samples
    metabarlist.out <- metabarlist_generator(reads = reads.out, 
                                             motus = motus.out, pcrs = pcrs.out, samples = data.frame(sample.out))
    return(metabarlist.out)
  }
}