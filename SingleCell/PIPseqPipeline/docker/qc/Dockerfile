# Dockerfile for PIPseq QC Pipeline
# Miniforge (conda-forge only, Ubuntu 24.04 base). The previous base, continuumio/miniconda3:24.1.2-0,
# runs Debian 11 "bullseye", whose packages left deb.debian.org when its LTS ended (apt-get: 404).
# Miniforge also avoids Anaconda's `defaults` channel and its Terms of Service/licensing.
# Pinned by digest (multi-arch index of tag 26.9.4-2, checked against Docker Hub 2026-12-08) so a
# re-pushed tag can't change the base; built by conda-forge from github.com/conda-forge/miniforge-images
# (ubuntu:noble + the Miniforge installer). To update, bump the tag and replace the digest with the
# new tag's index digest.
FROM condaforge/miniforge3:26.9.4-2@sha256:3a0d9b6b5d8b9059aca9b82ee7660b5f558b71fe764b94dea294549e88287bcf

# Set working directory
WORKDIR /app

# Install system dependencies. git is needed to clone crispat below; procps provides `ps`, which
# Nextflow runs inside each task's container to record its CPU/memory usage (trace metrics).
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y \
    build-essential \
    git \
    procps \
    && rm -rf /var/lib/apt/lists/*

# Create a dedicated conda environment with the Python packages. Python stays pinned to 3.10 so the
# stack stays close to what the pipeline was validated with (e.g. pandas 2.x, anndata 0.11.x). It's a
# separate env, not the base one, because the base env's own conda may no longer run on Python 3.10.
RUN conda create -y -n qc --override-channels -c conda-forge -c bioconda \
    python=3.10 \
    pandas \
    numpy \
    scanpy \
    anndata \
    matplotlib \
    scipy \
    && conda clean -a -y
ENV PATH=/opt/conda/envs/qc/bin:${PATH}

    # Copy requirements.txt and install Python packages
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# CRISPAT needs PyTorch (via pyro-ppl). Install the CPU-only build first: the QC tasks don't run on
# GPUs, and a plain `pip install` would pull the much larger CUDA build plus NVIDIA libraries.
# crispat only requires torch>=2.2.0, which this satisfies, so its install below keeps it.
RUN pip install --no-cache-dir torch --index-url https://download.pytorch.org/whl/cpu

RUN git clone https://github.com/michaelgatzen/crispat.git
RUN cd crispat && pip install --no-cache-dir .

# Candidate PIPseq barcode sequence lists for the PREFLIGHT_CHECKS process (bin/preflight_check_barcode_sequence_list.py).
# Not in git (the repo is public): put them into qc/barcode_lists/ before building -- see
# qc/barcode_lists/README.md. The md5 check makes the build fail if either is missing or different.
COPY barcode_lists/pipseq_barcode_sequence.txt barcode_lists/whitelist_ealr_crispr_20241217.txt /opt/pipseq_barcode_lists/
RUN cd /opt/pipseq_barcode_lists && \
    printf '%s  %s\n' \
        cb16bd781b8b3759995099b0c3951d21 pipseq_barcode_sequence.txt \
        dd93afa3bdb27724540c0b6900a6beb2 whitelist_ealr_crispr_20241217.txt \
    | md5sum -c - && \
    chmod 644 /opt/pipseq_barcode_lists/*

# Set PATH for scripts
ENV PATH="/app/bin:${PATH}"

# Give all users full access to /app
RUN chmod -R 777 /app

CMD ["/bin/bash"]
