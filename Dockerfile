FROM continuumio/miniconda3:latest

WORKDIR /app

RUN conda create -n genophi_env python=3.12.5 -y
RUN conda install -n genophi_env -c conda-forge -c bioconda prodigal pharokka mmseqs2 -y

COPY requirements.txt .
RUN conda run -n genophi_env pip install -r requirements.txt

RUN echo "conda activate genophi_env" >> ~/.bashrc

# Instalăm Prodigal direct din utilitarele de sistem Linux
RUN apt-get update && apt-get install -y prodigal

RUN apt-get update && apt-get install -y prodigal mmseqs2

RUN /opt/conda/envs/genophi_env/bin/pip uninstall -y pyarrow && \
    /opt/conda/envs/genophi_env/bin/pip install "numpy==1.26.4" fastparquet

RUN /opt/conda/envs/genophi_env/bin/pip install "openpyxl"

ENV PATH=/opt/conda/envs/genophi_env/bin:$PATH

CMD ["/bin/bash"]