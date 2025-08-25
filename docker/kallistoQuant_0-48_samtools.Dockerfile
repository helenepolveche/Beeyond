FROM continuumio/miniconda3:latest

# Installer kallisto 0.48.0 et samtools depuis Bioconda
RUN conda install -y -c bioconda -c conda-forge \
kallisto=0.48.0 \
samtools \
&& conda clean --all --yes

# Définir le PATH
ENV PATH=/opt/conda/bin:$PATH

# Vérifier les versions à la build
RUN kallisto version && samtools --version