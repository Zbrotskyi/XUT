FROM ubuntu:22.04

ARG DEBIAN_FRONTEND=noninteractive

# Basics + tini (clean shutdowns)
RUN apt-get update && apt-get install -y --no-install-recommends \
    wget git curl vim bzip2 ca-certificates tini \
    openbabel \
    clustalo && \
    rm -rf /var/lib/apt/lists/*

# ---- Miniforge (conda-forge only; avoids Anaconda TOS) ----
ENV CONDA_DIR=/opt/conda
RUN wget -O /tmp/miniforge.sh \
      https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh && \
    bash /tmp/miniforge.sh -b -p "$CONDA_DIR" && rm /tmp/miniforge.sh
ENV PATH="$CONDA_DIR/bin:$PATH"

# Use conda-forge with strict priority
RUN conda config --system --add channels conda-forge && \
    conda config --system --set channel_priority strict

RUN conda install -n base -c conda-forge biopython rdkit pydantic pyyaml pandas tqdm && conda clean -afy
# Install Jupyter in base so kernels are discoverable and 'jupyter' is available
RUN conda install -y jupyterlab notebook ipykernel && conda clean -afy

# ── Env 1: getcontacts ──────────────────────────────────────────────────
RUN conda create -y -n getcontacts python=3.9 && \
    conda install -y -n getcontacts \
        vmd-python \
        netcdf4 \
        tk=8.6 \
        numpy \
        scipy \
        expat \
        matplotlib \
        scikit-learn \
        pytest \
        pandas \
        seaborn \
        cython \
        ipykernel && \
    conda clean -afy

# Clone getcontacts repo (tools live here)
RUN git clone https://github.com/getcontacts/getcontacts.git /opt/getcontacts

# After: RUN git clone https://github.com/getcontacts/getcontacts.git /opt/getcontacts

# Ensure script has a shebang and is executable
RUN head -n1 /opt/getcontacts/get_static_contacts.py | grep -q '^#!' || \
      sed -i '1i #!/usr/bin/env python3' /opt/getcontacts/get_static_contacts.py && \
    chmod +x /opt/getcontacts/get_static_contacts.py

# Create a wrapper that runs it with the correct conda env
RUN printf '%s\n' '#!/usr/bin/env bash' \
                 'exec conda run -n getcontacts python /opt/getcontacts/get_static_contacts.py "$@"' \
      > /usr/local/bin/get_static_contacts && \
    chmod +x /usr/local/bin/get_static_contacts


# Register Jupyter kernel for getcontacts
RUN conda run -n getcontacts python -m ipykernel install --name getcontacts --display-name "Python (getcontacts)"

RUN echo 'export PATH=$PATH:/opt/getcontacts' >> /root/.bashrc

# ── Env 2: paras ────────────────────────────────────────────────────────
# Core conda deps from bioconda/conda-forge
RUN conda create -y -n paras python=3.9 && \
    conda install -y -n paras -c bioconda -c conda-forge \
        muscle=3.8.1551 \
        hmmer2 \
        pip \
        ipykernel && \
    conda clean -afy

# Pip deps in paras
RUN conda run -n paras pip install \
        pikachu-chem \
        joblib \
        scikit-learn==1.2.0 \
        biopython==1.80 \
        numpy==1.25.2

# Clone and install parasect into paras env
RUN git clone https://github.com/BTheDragonMaster/parasect.git /opt/parasect
# If you have local models, uncomment the next two lines and ensure the folder exists at build time:

COPY models/ /opt/parasect/paras/models/random_forest/

# RUN touch /opt/parasect/paras/models/random_forest/__init__.py
RUN conda run -n paras pip install /opt/parasect

# Register Jupyter kernel for paras
RUN conda run -n paras python -m ipykernel install --name paras --display-name "Python (paras)"

# Auto-activate conda env on login
RUN echo ". $CONDA_DIR/etc/profile.d/conda.sh" >> /root/.bashrc && \
    echo "conda activate base" >> /root/.bashrc


ENV SHELL=/bin/bash

# Workspace
RUN mkdir -p /workspace
WORKDIR /workspace

# Jupyter config
RUN jupyter lab --generate-config
RUN echo "c.ServerApp.open_browser = False" >> /root/.jupyter/jupyter_server_config.py
RUN python3 -c "from jupyter_server.auth import passwd; print(passwd('nrps'))" > /tmp/passwd_hash && \
    echo "c.ServerApp.password = u'$(cat /tmp/passwd_hash)'" >> /root/.jupyter/jupyter_server_config.py

EXPOSE 8888

# Use tini as init; start Jupyter via CMD
ENTRYPOINT ["/usr/bin/tini", "--"]
CMD ["jupyter", "lab", "--ip=0.0.0.0", "--port=8888", "--allow-root"]
