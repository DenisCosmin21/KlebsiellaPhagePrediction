FROM continuumio/miniconda3:latest

WORKDIR /app

RUN conda create -n genophi_env python=3.12.5 -y && \
    conda install -n genophi_env -c conda-forge -c bioconda prodigal pharokka mmseqs2 minimap2 -y && \
    conda clean -afy

COPY requirements.txt .
RUN /opt/conda/envs/genophi_env/bin/pip install --no-cache-dir -r requirements.txt

RUN echo "conda activate genophi_env" >> ~/.bashrc

ENV PATH=/opt/conda/envs/genophi_env/bin:$PATH

CMD ["/bin/bash"]