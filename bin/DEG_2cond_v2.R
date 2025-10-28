#!/usr/bin/env Rscript

########################
### 2023-08-21 #########
### H. Polveche ########
########################


################
### Params #####
################

set.seed(123) # Random reproducible

library(optparse)

option_list = list(
  make_option(c("-a", "--cond1"), type="character", default=NULL,
              help="csv file with raw counts for the condition 1", metavar="character"),
  make_option(c("-b", "--cond2"), type="character", default=NULL,
              help="csv file with raw counts for the condition 2 (control condition)", metavar="character"),
  make_option(c("-o", "--out"), type="character", default="./",
              help="output repertory [default= %default]", metavar="character"),
  make_option(c("-f", "--lfch"), type="double", default=0.4,
              help="log2FoldChange Threshold [default= %default]", metavar="number"),
  make_option(c("-c", "--coordFile"), type="character", default=NULL,
              help="xlsx GenesAndRT_infos file", metavar="character")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);


################
### Packages ###
################

suppressPackageStartupMessages(library(tidyverse, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(DESeq2, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(viridis, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(gplots, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(openxlsx, quietly = T, warn.conflicts = F))

#################
### Functions ###
################# 

# custom.xlsx <- function(wb, tabl, n1, n2, n.sh, namesheet, coordFile){
#   ## custom xlsx final file
#   
#   addWorksheet(wb, namesheet)
#   writeData(wb, sheet = n.sh, tabl, rowNames = FALSE)
#   
#   hs <- createStyle(fontSize = 10, fgFill = "#dee6ef",
#                     halign = "center", valign = "center", textDecoration = "Bold",
#                     border = "TopBottomLeftRight") #, textRotation = 45)
#   
#   co.style <- createStyle(fontSize = 10,
#                           halign = "center", valign = "center")
#   
#   cond1.style <- createStyle(fontSize = 10, fgFill = "#ffffd7",
#                              halign = "center", valign = "center")
#   cond2.style <- createStyle(fontSize = 10, fgFill = "#e8f2a1",
#                              halign = "center", valign = "center")
#   sig.style <- createStyle(fontSize = 10, fgFill = "#729fcf",
#                            halign = "center", valign = "center")
#   
#   addStyle(wb, n.sh , co.style, rows = 2:(nrow(tabl) +1), 
#            cols = 1:ncol(tabl), gridExpand = T)
#   addStyle(wb, n.sh , hs, rows = 1, cols = 1:ncol(tabl))
#   addStyle(wb, n.sh , hs, rows = 2:(nrow(tabl) +1), cols = 1)
#   
#   
#   addStyle(wb, n.sh , cond1.style, rows = 2:(nrow(tabl) +1), 
#            cols = 8:(7+length(n1)), gridExpand = T)
#   addStyle(wb, n.sh , cond1.style, rows = 2:(nrow(tabl)+1), 
#            cols = (7+length(n1)+length(n2)) + 1 , gridExpand = T)
#   addStyle(wb, n.sh , cond2.style, rows = 2:(nrow(tabl)+1), 
#            cols = (7+length(n1)+length(n2)) + 2 , gridExpand = T)
#   
#   addStyle(wb, n.sh , cond2.style, rows = 2:(nrow(tabl)+1), gridExpand = T,
#            cols = (8+length(n1)):(7+length(n1)+length(n2)) )
#   addStyle(wb, n.sh, sig.style, rows = 2:(nrow(tabl)+1), cols = 6:7, gridExpand = T)
#   
#   setColWidths(wb, sheet = n.sh, cols = 1, widths = 30)
#   setColWidths(wb, sheet = n.sh, cols = 2:ncol(tabl), widths = 10)
#   
#   return(wb)
# }

custom.xlsx <- function(wb, tabl, coldata, namesheet = "Sheet1", n.sh = NULL){
  ## custom xlsx final file
  
  sheet_use <- if (!is.null(namesheet)) namesheet else n.sh
  if (is.null(sheet_use)) stop("Spécifie 'namesheet' (nom) ou 'n.sh' (index) pour la feuille.")
  
  addWorksheet(wb, sheet_use)
  writeData(wb, sheet = sheet_use, tabl, rowNames = FALSE, na.string = "NA")
  
  # Styles
  hs <- createStyle(fontSize = 10, fgFill = "#dee6ef",
                    halign = "center", valign = "center", textDecoration = "Bold",
                    border = "TopBottomLeftRight")
  co.style   <- createStyle(fontSize = 10, halign = "center", valign = "center")
  cond1.style <- createStyle(fontSize = 10, fgFill = "#ffffd7", halign = "center", valign = "center")
  cond1.exon.style <- createStyle(fontSize = 10, fgFill = "gold", halign = "center", valign = "center")
  cond2.style <- createStyle(fontSize = 10, fgFill = "#e8f2a1", halign = "center", valign = "center")
  cond2.exon.style <- createStyle(fontSize = 10, fgFill = "lightgreen", halign = "center", valign = "center")
  ratios.style <- createStyle(fontSize = 10, fgFill = "#ffe5cc", halign = "center", valign = "center")
  sig.style   <- createStyle(fontSize = 10, fgFill = "#729fcf", halign = "center", valign = "center")
  
  
  cn <- colnames(tabl)
  
  # stats (ID..padj)
  stats_names <- c("ID","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")
  stats_cols <- which(cn %in% stats_names)
  stats_block <- if (length(stats_cols) > 0) seq(min(stats_cols), max(stats_cols)) else integer(0)
  
  # colonnes samples par coldata
  sample_cols <- which(cn %in% rownames(coldata))
  get_samples <- function(cond, typ) {
    sams <- rownames(coldata)[coldata$condition == cond & coldata$type == typ]
    which(cn %in% sams)
  }
  cond1_exon_cols <- get_samples("cond1", "exon")
  cond1_RT_cols   <- get_samples("cond1", "RT")
  cond2_exon_cols <- get_samples("cond2", "exon")
  cond2_RT_cols   <- get_samples("cond2", "RT")
  
  # colonnes moyennes
  mean_cond1_cols <- which(cn %in% c("mean_cond1_RT"))
  mean_cond1_exon_cols <- which(cn %in% c("mean_cond1_exon"))
  mean_cond2_cols <- which(cn %in% c("mean_cond2_RT"))
  mean_cond2_exon_cols <- which(cn %in% c("mean_cond2_exon"))
  
  # colonnes ratios (on garde une teinte dédiée si tu veux conserver l’orange)
  ratio_cond1_cols <- which(cn %in% c("ratio_cond1"))
  ratio_cond2_cols <- which(cn %in% c("ratio_cond2"))
  ratio_diff_cols <- which(cn %in% c("diff_ratio"))
  
  # colonnes coordonnées (non colorées)
  coords_names <- c("strand","chrom","start_exon","end_exon","size_exon","start_RT","end_RT","size_RT")
  coords_cols <- which(cn %in% coords_names)
  
  # colonnes significatives
  sig_cols <- which(cn %in% c("pvalue","padj"))
  
  # -- appliquer styles
  n_rows <- nrow(tabl) + 1
  n_cols <- ncol(tabl)
  
  addStyle(wb, sheet_use, co.style, rows = 2:n_rows, cols = 1:n_cols, gridExpand = TRUE)
  addStyle(wb, sheet_use, hs, rows = 1, cols = 1:n_cols, gridExpand = TRUE)
  addStyle(wb, sheet_use, hs, rows = 2:n_rows, cols = 1, gridExpand = TRUE)
  
  if (length(cond1_exon_cols)) addStyle(wb, sheet_use, cond1.exon.style, rows = 2:n_rows, cols = cond1_exon_cols, gridExpand = TRUE)
  if (length(cond1_RT_cols))   addStyle(wb, sheet_use, cond1.style, rows = 2:n_rows, cols = cond1_RT_cols,   gridExpand = TRUE)
  if (length(cond2_exon_cols)) addStyle(wb, sheet_use, cond2.exon.style, rows = 2:n_rows, cols = cond2_exon_cols, gridExpand = TRUE)
  if (length(cond2_RT_cols))   addStyle(wb, sheet_use, cond2.style, rows = 2:n_rows, cols = cond2_RT_cols,   gridExpand = TRUE)
  
  # pvalue/padj en bleu
  if (length(sig_cols)) addStyle(wb, sheet_use, sig.style, rows = 2:n_rows, cols = sig_cols, gridExpand = TRUE)
  
  # moyennes : cond1 comme cond1.style ; cond2 comme cond2.style
  if (length(mean_cond1_cols)) addStyle(wb, sheet_use, cond1.style, rows = 2:n_rows, cols = mean_cond1_cols, gridExpand = TRUE)
  if (length(mean_cond2_cols)) addStyle(wb, sheet_use, cond2.style, rows = 2:n_rows, cols = mean_cond2_cols, gridExpand = TRUE)
  if (length(mean_cond1_exon_cols)) addStyle(wb, sheet_use, cond1.exon.style, rows = 2:n_rows, cols = mean_cond1_exon_cols, gridExpand = TRUE)
  if (length(mean_cond2_exon_cols)) addStyle(wb, sheet_use, cond2.exon.style, rows = 2:n_rows, cols = mean_cond2_exon_cols, gridExpand = TRUE)
  
  # ratios en orange clair (ou enlève si tu ne veux pas de couleur)
  if (length(ratio_cond1_cols)) addStyle(wb, sheet_use, cond1.style, rows = 2:n_rows, cols = ratio_cond1_cols, gridExpand = TRUE)
  if (length(ratio_cond2_cols)) addStyle(wb, sheet_use, cond2.style, rows = 2:n_rows, cols = ratio_cond2_cols, gridExpand = TRUE)
  if (length(ratio_diff_cols)) addStyle(wb, sheet_use, ratios.style, rows = 2:n_rows, cols = ratio_diff_cols, gridExpand = TRUE)
  
  # pas de couleur pour coords_cols (intentionnelle)
  
  # confort
  setColWidths(wb, sheet = sheet_use, cols = 1, widths = 30)
  setColWidths(wb, sheet = sheet_use, cols = 2:n_cols, widths = 10)
  freezePane(wb, sheet = sheet_use, firstActiveRow = 2, firstActiveCol = 2)
  addFilter(wb, sheet = sheet_use, rows = 1, cols = 1:n_cols)
  
  return(wb)
}


DEG_conds <- function(cts.cond1 , cts.cond2 , output = "./", LFCh = 0.4, coordFile ){
  ### cts.cond1 : rawcount file (csv) to condition (eg. siDDX)
  ### cts.cond2 : rawcounts file (csv) to control consition (eg. siGL2)
  ### output : directory for results
  ### LFCh : Log2FoldChange threshold
  ### DEG with DESeq2 to Find Readthrough
  ### coordFile : GenesAndRT_info excel file
  
  message(" - Formatting input files")
  
  # no RT count cond1
  cts.noRT.cond1 <- read.csv2(cts.cond1, header = T) %>% 
    select(-ends_with("_RT"))
  
  # RT count cond1
  cts.cond1 <- read.csv2(cts.cond1, header = T) %>% 
    select(c(ID, ends_with("_RT")))
  
  names.noRT.cond1 <- colnames(cts.noRT.cond1)[c(2:ncol(cts.noRT.cond1))]
  names.cond1 <- colnames(cts.cond1)[c(2:ncol(cts.cond1))]
  
  # no RT count cond2
  cts.noRT.cond2 <- read.csv2(cts.cond2, header = T) %>% 
    select(-ends_with("_RT"))
  
  # RT count cond2
  cts.cond2 <-  read.csv2(cts.cond2, header = T)%>% 
    select(c(ID, ends_with("_RT")))
  
  names.noRT.cond2 <- colnames(cts.noRT.cond2)[c(2:ncol(cts.noRT.cond2))]
  names.cond2 <- colnames(cts.cond2)[c(2:ncol(cts.cond2))]
  
  cts <- cts.cond1 %>%
    left_join(cts.cond2, by = "ID") %>%
    left_join(cts.noRT.cond1, by = "ID") %>%
    left_join(cts.noRT.cond2, by = "ID")
  
  rownames(cts) <- cts$ID
  cts <- cts[,c(2:ncol(cts))]
  
  coldata <- as.data.frame(matrix(nc=3, nr = length(names.cond1) + length(names.cond2) + length(names.noRT.cond1) + length(names.noRT.cond2) ))
  colnames(coldata) <- c("sampleNames", "condition","type")
  coldata$sampleNames <- c(names.cond1, names.cond2, names.noRT.cond1, names.noRT.cond2)
  coldata$condition <- as.factor(c(rep("cond1", length(names.cond1)) , rep("cond2", length(names.cond2)), rep("cond1", length(names.noRT.cond1)) , rep("cond2", length(names.noRT.cond2))    ))
  coldata$type <- as.factor(c(rep("RT", (length(names.cond1) + length(names.cond2))) , rep("exon", (length(names.noRT.cond1) + length(names.noRT.cond2)) )    ))
  rownames(coldata) <- coldata$sampleNames
  
  message(" - DEG analysis")  
 
  # cts.filtre <- cts %>% 
  #   mutate(
  #     mean_all = rowMeans(.)  # moyenne colonnes sans
  #   ) %>% 
  #   filter(mean_all > 5) %>%
  #   select(-mean_all) %>% 
  #   mutate(
  #     mean_exon = rowMeans(select(., -contains("_RT")))  # moyenne colonnes sans "_RT"
  #   ) %>%
  #   mutate(
  #     mean_RT = rowMeans(select(., contains("_RT"))) 
  #   ) %>% 
  #   filter(mean_exon > 5) %>%
  #   filter(mean_RT > 5) %>%
  #   select(-mean_exon) 
  
  cond_rt_cols <- split(
    rownames(coldata)[coldata$type == "RT"],
    coldata$condition[coldata$type == "RT"]
  )
  
  # cols = vecteur des noms de colonnes RT pour une condition
  pos_counts <- lapply(cond_rt_cols, function(cols) {
    rowSums(as.matrix(cts[, cols, drop = FALSE]) > 0)
  })
  pos_counts <- as.data.frame(pos_counts)
  colnames(pos_counts) <- paste0("n_RT_pos_", names(cond_rt_cols))
  
  cts_aug <- bind_cols(cts, pos_counts)
  
  cond_rt_cols_exons <- split(
    rownames(coldata)[coldata$type == "exon"],
    coldata$condition[coldata$type == "exon"]
  )
  
  # cols = vecteur des noms de colonnes RT pour une condition
  pos_counts_ex <- lapply(cond_rt_cols_exons, function(cols) {
    rowSums(as.matrix(cts[, cols, drop = FALSE]) > 0)
  })
  pos_counts_ex <- as.data.frame(pos_counts_ex)
  colnames(pos_counts_ex) <- paste0("n_exon_pos_", names(cond_rt_cols_exons))
  
  cts_aug <- bind_cols(cts_aug, pos_counts_ex)
  
  ## filtre ≥ 2 RT>0 dans ≥ 1 condition
  cts.filtre <- cts_aug %>%
    mutate(mean_all  = rowMeans(pick(everything()))) %>%
    filter(mean_all > 5) %>%
    select(-mean_all) %>%
    mutate(mean_exon = rowMeans(select(., -contains("_RT"))) ) %>%  # moyenne colonnes sans "_RT"
    #mutate(mean_RT = rowMeans(select(., contains("_RT"))) ) %>% 
    filter(mean_exon > 5) %>%
    #filter(mean_RT > 5) %>%
    filter(if_any(starts_with("n_RT_pos_"), ~ .x >= 2)) %>%
    filter(if_all(starts_with("n_exon_pos_"), ~ .x >= 2)) %>%
    select(-mean_exon, -starts_with("n_RT_pos_"), -starts_with("n_exon_pos_")) 
    
  
  cts.filtre <- cts.filtre[,c(order(colnames(cts.filtre)))]
  coldata <- coldata[order(coldata$sampleName),]
  
  dds <- DESeqDataSetFromMatrix(countData = cts.filtre, colData = coldata,
                                design = ~ condition * type )
  
  dds$condition <- relevel(dds$condition, ref = "cond2")
  dds$type   <- relevel(dds$type, ref = "exon")
  
  dds <- DESeq(dds)
  
  resGA <- results(dds, name="conditioncond1.typeRT", 
                   lfcThreshold=LFCh, altHypothesis="greaterAbs" ) # (DDXRT​−DDXexon​)−(siGL2RT​−siGL2exon​)
  
  counts_normalise <- counts(dds, norm=T)
  write.table(counts_normalise,
              file=paste0(output, "normcounts.csv"), 
              sep=";", dec=",")
  
  write.table(counts(dds, norm=F),
              file=paste0(output, "rawcounts.csv"), 
              sep=";", dec=",")
  
  # resGA <- results(dds, contrast=c("condition","cond1", "cond2"), 
  #                  lfcThreshold=LFCh, altHypothesis="greaterAbs")  # lfcThreshold=0.4
  message("   \n")
  message (paste0("|Log2FoldChange| Threshold > ", LFCh))
  message(paste0( "Number of genes with Readthrough : ",
                  nrow(resGA[which((resGA$padj < 0.05) & resGA$baseMean > 20 ),]) # Up
  ))
  
  message(" - Plots")
  rld <- rlogTransformation(dds, blind=TRUE, fitType = "local")
  vsd <- varianceStabilizingTransformation(dds, blind=TRUE, fitType = "local")
  vstMat = assay(vsd)
  
  pdf(paste0(output, "DEG_plots.pdf"))
  
  condcols=c("firebrick","steelblue")
  names(condcols)=unique(coldata$condition)
  
  ylim <- c(-10,10)
  drawLines <- function() abline(h=c(-0.4,0.4),col="steelblue",lwd=2)
  plotMA(resGA, ylim=ylim); drawLines()
  
  hits=rownames(resGA[which((resGA$padj < 0.05) & resGA$baseMean > 20 ),])
  
  plot(resGA$log2FoldChange,-log(resGA$padj,10),
       ylab='-log10(Adjusted P)',
       xlab="Log2 FoldChange",
       pch=19,cex=0.5, col = "dimgray"
  )      
  
  points(resGA[hits,'log2FoldChange'],
         -log(resGA[hits,'padj'],10),
         pch=19,
         cex=0.5,
         col="steelblue"
  )
  abline(h=-log10(0.05),lty=3)
  abline(v=-LFCh,lty=3)
  abline(v=LFCh,lty=3)
  
  
  barplot(colSums(counts(dds, normalized=F)), col=condcols[as.factor(coldata$condition)], 
          las=2,cex.names=0.4,
          main='Pre Normalised Counts')
  
  barplot(colSums(counts(dds, normalized=T)), col=condcols[as.factor(coldata$condition)], 
          las=2,cex.names=0.4,
          main='Post Normalised Counts')
  
  pcaData <- plotPCA(rld, intgroup=c("condition", "type"), returnData=TRUE, ntop = nrow(rld))
  percentVar <- round(100 * attr(pcaData, "percentVar"))
  
  ggplot(pcaData, aes(PC1, PC2, color=condition, shape = type)) +
    geom_point(size=3) +
    xlab(paste0("PC1: ",percentVar[1],"% variance")) +
    ylab(paste0("PC2: ",percentVar[2],"% variance")) + 
    coord_fixed()
  
  sampleDists <- dist( t( assay(rld) ) )
  sampleDistMatrix <- as.matrix( sampleDists )
  colours <- inferno(255)
  heatmap.2( sampleDistMatrix, trace="none", col=colours, margins=c(15,15), 
             cexRow=0.5, cexCol=0.5)
  
  plotDispEsts(dds)
  
  dev.off()
  
  write.table(resGA, paste0(output, "cond1-vs-cond2_all_genes.csv"), 
              sep =  ";", dec = ",")
  write.table(resGA[which((resGA$padj < 0.05) & resGA$baseMean > 20 ),], 
              paste0(output, "cond1-vs-cond2_sig_log2FC", LFCh,"_padj005_BM20.csv"),
              sep = ";", dec = ",")
  
  
  message(" - Final Excel File")
  
  
  resGA.m <- merge(as.data.frame(resGA), round(counts_normalise, digit = 2), by = "row.names")
  colnames(resGA.m)[1] <- "ID"
  resGA.m[,c(2:5)] <- round(resGA.m[,c(2:5)], digits = 2)
  
  count_cols <- intersect(colnames(resGA.m), rownames(coldata))
  
  means_df <- resGA.m %>%
    select(ID, all_of(count_cols)) %>%
    pivot_longer(-ID, names_to = "sample", values_to = "count") %>%
    left_join(coldata %>% rownames_to_column("sample"), by = "sample") %>%
    group_by(ID, condition, type) %>%
    summarise(mean_count = mean(count, na.rm = TRUE), .groups = "drop") %>%
    unite("mean_label", condition, type, sep = "_") %>%
    pivot_wider(names_from = mean_label, values_from = mean_count)
  
  resGA.m.means <- resGA.m %>%
    left_join(means_df, by = "ID") %>% 
    dplyr::rename(mean_cond1_exon = cond1_exon,
           mean_cond1_RT   = cond1_RT,
           mean_cond2_exon = cond2_exon,
           mean_cond2_RT   = cond2_RT) %>%
    mutate(
      ratio_cond1 = if_else(mean_cond1_exon >= 10,
                            100 * mean_cond1_RT / mean_cond1_exon, NA_real_),
      ratio_cond2 = if_else(mean_cond2_exon >= 10,
                            100 * mean_cond2_RT / mean_cond2_exon, NA_real_),
      diff_ratio  = ratio_cond1 - ratio_cond2
    ) %>% 
    mutate(across(
      c(mean_cond1_exon, mean_cond1_RT,
        mean_cond2_exon, mean_cond2_RT,
        ratio_cond1, ratio_cond2, diff_ratio),
      ~ round(.x, 2)
    ))
  
  
  coordF <- read.xlsx(coordFile)
  
  ## Créer un tableau avec symbol (sans _RT), strand, chr, start.exon, end.exon, size.exon, start.RT, end.RT, size.RT
  exon.data <- coordF %>% 
    filter(!str_detect(symbol, "_RT")) %>% 
    mutate(symbol_base = symbol) # ajouter une colonne de base
  
  rt.data <- coordF %>% 
    filter(str_detect(symbol, "_RT")) %>% 
    mutate(symbol_base = str_remove(symbol, "_RT$")) # retirer le suffixe "_RT"
  
  coordF.form <- exon.data %>%
    select(symbol_base, strand, chrom = chrom, start_exon = start, end_exon = end, size_exon = size) %>%
    left_join(rt.data %>% 
                select(symbol_base, start_RT = start, end_RT = end, size_RT = size), 
              by = "symbol_base")
  
  res.coord <- merge(resGA.m.means, coordF.form, by.x = "ID", by.y = "symbol_base")
  
  res.sig.m <- res.coord[which((res.coord$padj < 0.05) & res.coord$baseMean > 20 ),]
  res.sig.m <- res.sig.m %>% 
    arrange(desc(abs(diff_ratio)))
  
  wb <- createWorkbook()
  wb <- custom.xlsx(wb=wb, tabl = res.sig.m, coldata = coldata, n.sh = 1, namesheet = "sig")
  wb <- custom.xlsx(wb=wb, tabl = res.coord, coldata = coldata, n.sh = 1, namesheet = "all")
  saveWorkbook(wb, paste0(output,"cond1-vs-cond2_DESeq2_results.xlsx"), overwrite = TRUE)
  
  message(" - Done")
}



#################
### __main__ ####
################# 


# cts.cond1 <- "./results/siDDX/rawcounts.csv"
cts.cond1 <- "./results_GRCh38_20251001/DEG/siDDX/siDDX_rawcounts.csv"
cts.cond2 <- "./results_GRCh38_20251001/DEG/siGL2/siGL2_rawcounts.csv"
# cts.cond2 <- "./results/siGL2/rawcounts.csv"
output <- "./results_GRCh38_20251001/DEG/testGlm_siDDX-vs-siGL2"
LFCh <- 0.4
coordFile <- "./results_GRCh38_20251001/GenesAndRT_infos_10000bases_readthrough_GRCh38.99_20250930.xlsx"

DEG_conds(cts.cond1 = opt$cond1, cts.cond2 = opt$cond2, 
          output = opt$out, LFCh = opt$lfch, coordFile = opt$coordFile )
# DEG_conds(cts.cond1 , cts.cond2 , output, LFCh)









