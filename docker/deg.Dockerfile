FROM rocker/r-ver:4.3.2

RUN apt-get update && apt-get install -y \
    libcurl4-openssl-dev libssl-dev libxml2-dev \
    libfontconfig1-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
    libblas-dev liblapack-dev gfortran && \
    rm -rf /var/lib/apt/lists/*

# (optionnel) installer littler si tu en as besoin — mais ne touche pas au lien s'il existe déjà
RUN R -e "if(!'littler' %in% rownames(installed.packages())) install.packages('littler', repos='https://cloud.r-project.org')" && \
    test -e /usr/local/bin/install2.r || ln -s /usr/local/lib/R/site-library/littler/examples/install2.r /usr/local/bin/install2.r

# Bioconductor (DESeq2) puis CRAN
RUN R -e "if(!requireNamespace('BiocManager', quietly=TRUE)) install.packages('BiocManager', repos='https://cloud.r-project.org'); \
          BiocManager::install('DESeq2', ask=FALSE)" && \
    /usr/local/bin/install2.r --error tidyverse doFuture viridis gplots
    
RUN Rscript -e "install.packages('optparse', repos='https://cloud.r-project.org')"

WORKDIR /work
CMD ["R"]

