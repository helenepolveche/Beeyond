# Bioconductor avec GenomicRanges/GenomicFeatures/rtracklayer préinstallés
FROM bioconductor/bioconductor_docker:RELEASE_3_19

# Outils d'installation R (install2.r) déjà présents dans l'image
RUN apt-get update && apt-get install -y --no-install-recommends \
libcurl4-openssl-dev libssl-dev libxml2-dev \
&& rm -rf /var/lib/apt/lists/*
  
# Paquets R (CRAN + Bioconductor)
# - txdbmaker (BioC)
# - dépendances de ton script
RUN R -q -e 'options(Ncpus=parallel::detectCores()); \
  if (!"BiocManager"%in% rownames(installed.packages())) install.packages("BiocManager"); \
  BiocManager::install(c("txdbmaker","GenomicFeatures","GenomicRanges","rtracklayer"), ask=FALSE, update=TRUE); \
  install.packages(c("tidyverse","optparse","valr","progress","doFuture","progressr","furrr","openxlsx","future"))'

# Répertoire de travail
WORKDIR /opt/ref2kallisto
ENV R_DEFAULT_INTERNET_TIMEOUT=300
