FROM curlimages/curl:8.8.0 AS fetcher
USER root
RUN mkdir -p /tmp/bin && \
    curl -fsSL -o /tmp/bin/bedGraphToBigWig \
      https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bedGraphToBigWig && \
    chmod +x /tmp/bin/bedGraphToBigWig

# Étape 2 : on part de bedtools biocontainers et on ajoute le binaire
FROM quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_2
COPY --from=fetcher /tmp/bin/bedGraphToBigWig /usr/local/bin/bedGraphToBigWig