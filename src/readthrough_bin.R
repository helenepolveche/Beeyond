########################
### 2023-07-24 #########
### H. Polveche ########
########################


#################
### Functions ###
#################



normalize.stranded <- function(bedVar, suf = "suf", pathOUT = "./"){
  ### bedVar : tableau de sortie du programme python ReadThrough X. Grand
  ### https://gitbio.ens-lyon.fr/xgrand/readthrough/-/tree/master/
  ### suf : suffix to output bed
  ### pathOUT : chemin pour les resultats 
  ### Formatage du tableau de sortie du programme de X. Grand
  
  
  vec.chr <- c(1:23, "X", "Y", "MT")
  
  dt <- data.frame(bedVar, start.exon=NA, end.exon=NA, region500=NA, 
                   end.rt = NA, V14=NA, V15=NA)
  dt <- dt %>% 
    mutate(start.exon = case_when(V6 == "+" ~ V9,
                                  V6 == "-" ~ V10
                                  )) %>% 
    mutate(end.exon = case_when(V6 == "+" ~ V10,
                                V6 == "-" ~ V9
                                )) %>% 
    mutate(region500 = case_when(V6 == "+" ~ V2,
                                V6 == "-" ~ V3
                                )) %>%
    mutate(end.rt = case_when(V6 == "+" ~ V3,
                              V6 == "-" ~ V2
                                )) %>% 
    mutate(V14 = case_when(V6 == "+" ~ V2,
                          V6 == "-" ~ V3
                                )) %>%
    mutate(V15 = case_when(V6 == "+" ~ V3,
                          V6 == "-" ~ V2
                                )) %>% 
    select(V1, V4, V6, V7, start.exon, end.exon, region500, end.rt, V14, V15) %>% 
    dplyr::rename("chr" = "V1",
           "strand" = "V6",
           "gene_symbol" = "V7",
           "ENSG" = "V4") %>% 
    filter(chr %in% vec.chr)
  
  bedT <- dt[,c("chr", "V14", "V15", "gene_symbol")]
  colnames(bedT) <- c("chr","start","end",  "gene_symbol")
  dt <- dt %>% 
    select(chr, strand, gene_symbol, ENSG, start.exon, end.exon, region500, end.rt)
  write_tsv(bedT, paste0(pathOUT,"Regions10500bases_toBedtools_", suf, ".bed"), 
            col_names = F )
  write_excel_csv(dt, paste0(pathOUT,"Regions10500bases_Coordinates_infos_", suf, ".csv"), 
                  delim = ";" )
 
  return(list("table" = dt, "bed" = bedT))
}



OneGeneBin <- function(bedT, tab, bin = 50){
  ### bedT : sortie 'bed' de la fonction normalize.stranded(), 
  ###     ligne i de la fonction bintab()
  ### tab : sortie 'table' de la fonction normalize.stranded(), 
  ###     ligne i de la fonction bintab()
  ### bon : taille d'un bin pour le decoupage
  ### Pour un ligne ( = chaque gene ) on va couper la région 500+10k bases
  ###     en bin de {bin}
  
  if (  ((abs(bedT[1, "start"] - bedT[1, "end"])) %% bin) %in% 0){
    stra <- tab[1, "strand"] 
    end.ex <- tab[1, "end.exon"]
    repet <- abs(bedT[1, "start"] - bedT[1, "end"]) / bin + 1
    tabi <- as.data.frame(matrix(nc=11, nr = repet -1))
    colnames(tabi) <- c("chr", "start", "end", "ID", "bins", "strand", 
                        "gene_symbol", "ENSG", "category","s.bed", "e.bed")
    tabi[, "gene_symbol"] <- rep(tab[1, "gene_symbol"], repet -1)
    tabi[, "chr"] <- rep(tab[1, "chr"], repet -1)
    tabi[, "ENSG"] <- rep(tab[1, "ENSG"], repet -1)
    tabi[, "strand"] <- rep(stra, repet -1)
    
    
    if(stra == "+"){
      bin2 <- bin
      
      vec <- seq(bedT[1, "start"], bedT[1, "end"], by = bin2)
      tabi[, "start"] <- vec[1:(repet-1)]
      tabi[, "s.bed"] <- vec[1:(repet-1)]
      tabi[, "end"] <- vec[2:repet] - 1
      tabi[, "e.bed"] <- vec[2:repet] - 1
      tabi[, "bins"] <- seq(1:(repet-1))
      
    } else {
      bin2 <- (-1) * bin
      vec <- seq(bedT[1, "start"], bedT[1, "end"], by = bin2)
      tabi[, "start"] <- vec[1:(repet-1)]
      tabi[, "end"] <- vec[2:repet] - 1
      tabi[, "e.bed"] <- vec[1:(repet-1)]
      tabi[, "s.bed"] <- vec[2:repet] - 1
      tabi[, "bins"] <- seq(1:(repet-1))
      
    }
   
    
    tabi <- tabi %>% 
      mutate(ID = paste0(gene_symbol, "_", bins)) %>% 
      mutate(category = case_when(stra == "+" ~ ifelse(end.ex >= start, "EXON", "RT"),
                                  stra == "-" ~ ifelse(end.ex >= start, "RT", "EXON")))
    
  }
}




bintab <- function(vars, bin = 50, n.worked = 6, suf = "suf", pathOUT = "./"){
  ### binage de tous les genes , parralelisation et optimisation de temps de calcul
  ### vars : result fonction normalize.stranded()
  ### suf : suffix to output bed
  ### pathOUT : chemin pour les resultats 
  
  tab <- vars$table
  bedT <- vars$bed
  
  set.seed(123) # Random reproducible
  
  registerDoFuture()
  plan(cluster, workers = n.worked)

  tabo <- foreach(i = 1:nrow(tab)) %dopar% { 
    OneGeneBin(bedT[i, ], tab[i, ], bin = 50)
  } 

  tabo <- compact(tabo)
  df <- dplyr::bind_rows(tabo)
  
  write_tsv(df[,c("chr", "s.bed", "e.bed", "ID")], paste0(pathOUT,"Regions_", bin, "bins_", 
                         suf, ".bed"), col_names = F )
  write_excel_csv(df, paste0(pathOUT,"Regions_", bin, "bins_", suf, ".csv"), delim = ";" )

 return(df)

}


countBAMwtBED <- function(bedfile, bamPath){
  ### bedfile : result de bintab()
  ### "./results/Regions_50bins_tutu.bed"
  ### bamPath : chemin du fichier bam
  ### "./results/DDX_6_aligned_sorted.filter.bin50.bam"
  
  gr_obj <-  rtracklayer::import(bedfile)
  bamFile <- Rsamtools::BamFile(bamPath)
  
  sigs.c <- bamCount(bamPath, gr_obj, mapq = 10, verbose=FALSE)
  sigs.p <- bamCoverage(bamPath, gr_obj, mapq = 10, verbose=FALSE)
  
  df.bin.c <- data.frame(df.bin, count=NA, moy=NA)
  df.bin.c[, "count"] <- sigs.c 
  df.bin.c[, "moy"] <- round(sigs.c / 50 )
  

  return(list("counts" = df.bin.c, "coverage" = sigs.p))
}

RT <- 10000
suf <- "titi"
out <- "./results/"
file <- "./data/Homo_sapiens.GRCh37.75.genes.gtf"
gtfConvert <- function(file, out = "./", suf = "suffix", RT=10000, vec.chr = c(1:23, "X", "Y", "MT")){
  ### file gtf with grep function
  ### e.g : 
  ### grep -P "\tgene\t" Homo_sapiens.GRCh37.75.gtf > Homo_sapiens.GRCh37.75.genes.gtf

  gtf <- rtracklayer::import(file)
  gtf <- gtf[which(gtf$gene_biotype %in% "protein_coding"),]
  gtf$score <- 0
  gtf$name <- paste0(gtf$gene_name,"_", gtf$gene_id)
  
  
  gtf10kb <- flank(gtf, start = FALSE, width = RT)
  gtf10kb$name <- paste0(gtf10kb$name, "_RT")
  
  rtracklayer::export(gtf, paste0(out, "Genes_", RT ,"bases_", suf ,".bed"), format="bed") #,object = gtf, genome = "hg19", format = "bed15", name = "GRCh37.75_genes")
  rtracklayer::export(gtf10kb, paste0(out, "GenesAndRT_", RT ,"bases_", suf ,".bed"), format="bed")
  
  gtf.r <- read_bed(paste0(out, "Genes_", RT ,"bases_", suf ,".bed")) %>% 
    filter(chrom %in% vec.chr)
  
  # On ne conserve que les chr canoniques et on place à 0 si strand (-) au lieu de valeur neg
  gtf10kb.r <- read_bed(paste0(out, "GenesAndRT_", RT ,"bases_", suf ,".bed")) %>% 
    filter(chrom %in% vec.chr) %>% 
    mutate(start = if_else(start < 0 , 0, start)) 
  
  gtf10kb.r.val <- as.data.frame(gtf10kb.r) %>% 
    rename(X4 = "symbol" ,
           X6 = "strand")
  gtf.r.val <- as.data.frame(gtf.r) %>% 
    rename(X4 = "symbol" ,
           X6 = "strand")
  
  # intersection pour avoir les zones RT chevauchant avec des genes
  overl <- valr::bed_intersect(gtf10kb.r.val, gtf.r.val, suffix = c("_10kb", "")) %>% 
    filter(.overlap > 0) %>% 
    filter((strand_10kb == strand)) %>% 
    mutate(end_10kb = if_else(strand_10kb == "+", start, end_10kb)) %>% 
    mutate(start_10kb = if_else(strand_10kb == "-", end, start_10kb)) %>% 
    select(chrom, start_10kb, end_10kb, symbol_10kb, X5_10kb, strand_10kb) %>% 
    filter(start_10kb - end_10kb < 0)
  
  # on corrige pour que la fin du RT ne soit pas de 10kb mais avant le debut du gene n+1
  gtf10kb.r.val2 <- gtf10kb.r.val 
  for (i in 1:nrow(overl)){
    if (overl[i, "symbol_10kb"] %in% gtf10kb.r.val2[,"symbol"]){
     gtf10kb.r.val2[which(gtf10kb.r.val2$symbol %in% 
                            overl[i, "symbol_10kb"]), c("start", "end")] <- overl[i, c("start_10kb", "end_10kb")] 
    }
  }
  
  #gtf10kb.r.val2 <-gtf10kb.r.val2[order(gtf10kb.r.val2$symbol),]
  #gtf.r.val <-gtf.r.val[order(gtf.r.val$symbol),]
  
  # On met le debut du RT au meme niveau que le gene associe
  for (i in 1:nrow(gtf10kb.r.val2)){
    if(gtf10kb.r.val2[i, "strand"] == "+"){
      gtf10kb.r.val2[i, "start"] <- gtf.r.val[which(gtf.r.val$symbol %in% str_replace(gtf10kb.r.val2[i, "symbol"], "_RT", "")), "start"] #which(gtf.r.val$symbol %in% str_replace(gtf10kb.r.val2[i, "symbol"], "_RT", ""))
      
    } else {
      gtf10kb.r.val2[i, "end"] <- gtf.r.val[which(gtf.r.val$symbol %in% str_replace(gtf10kb.r.val2[i, "symbol"], "_RT", "")), "end"] #which(gtf.r.val$symbol %in% str_replace(gtf10kb.r.val2[i, "symbol"], "_RT", ""))
      
    }
    
    
  }
  
  gtf10kb.r.val2 <- rbind(gtf10kb.r.val2, gtf.r.val)
  write_excel_csv(gtf10kb.r.val2, paste0(out, "GenesAndRT_", RT ,"bases_", suf ,".bed"), 
                  delim = "\t", col_names = F, quote="none")  
  
  return(list("Genes" = gtf.r.val, "RT" = gtf10kb.r.val2))
}

### Step 1
#### GTF select gene line
##grep -P "\tgene\t" Homo_sapiens.GRCh37.75.gtf > Homo_sapiens.GRCh37.75.genes.gtf

### Step 2 : bed pour avoir le gene puis le gene + 10kb
gtfC <- gtfConvert(file <- "./data/Homo_sapiens.GRCh37.75.genes.gtf",
                   out <- "./results/",
                   suf <- "tete",
                   RT <- 10000,
                   vec.chr = c(1:23, "X", "Y", "MT"))

### Step 3 : création d'un fasta file pour kallisto

## edtools getfasta -name -fi ~/XPS13-localENS/genomes/Homo_sapiens.GRCh37.dna.primary_assembly.fa -bed GenesAndRT_10000bases_tete.bed -fo Homo_sapiens.GRCh37.GenesAndRT.fasta


