FROM bioconductor/bioconductor_docker:RELEASE_3_19

# Dépendances système supplémentaires (si besoin pour CRAN packages comme openxlsx, viridis, etc.)
RUN apt-get update && apt-get install -y --no-install-recommends \
libcurl4-openssl-dev libssl-dev libxml2-dev \
libfontconfig1-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
libblas-dev liblapack-dev gfortran \
&& rm -rf /var/lib/apt/lists/*
  
  # Installer Bioconductor packages
  RUN Rscript -e "options(Ncpus = parallel::detectCores()); \
    BiocManager::install(c( \
      'txdbmaker', 'GenomicFeatures', 'GenomicRanges', 'rtracklayer', 'DESeq2'), ask=FALSE)"

# Installer CRAN packages
RUN Rscript -e "install.packages(c( \
  'tidyverse', 'optparse', 'valr', 'progress', \
  'doFuture', 'progressr', 'furrr', 'openxlsx', 'future', 'viridis', 'gplots'), \
  repos = 'https://cloud.r-project.org')"

# Installer littler + install2.r si tu veux l'utiliser (facultatif)
RUN Rscript -e "if (!'littler' %in% rownames(installed.packages())) install.packages('littler', repos='https://cloud.r-project.org')" && \
test -e /usr/local/bin/install2.r || \
ln -s /usr/local/lib/R/site-library/littler/examples/install2.r /usr/local/bin/install2.r

# Installer pdftools et gridExtra avec leurs dépendances système
RUN apt-get update && apt-get install -y --no-install-recommends \
    libpoppler-cpp-dev && \
    Rscript -e "install.packages(c('pdftools', 'gridExtra'), repos = 'https://cloud.r-project.org')" && \
    rm -rf /var/lib/apt/lists/*
    
RUN Rscript -e "install.packages('zoo', repos = 'https://cloud.r-project.org')"

# Répertoire de travail
WORKDIR /work
ENV R_DEFAULT_INTERNET_TIMEOUT=300
CMD ["R"]
