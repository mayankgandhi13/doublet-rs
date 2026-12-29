# Benchmark image: R 4.4, Seurat 6, DoubletFinder (pinned commit) and
# doubletrs. Build from the repository root:
#
#   docker build -f benchmark/container/Dockerfile -t doubletrs-bench .
#
# By default doubletrs is built from this checkout (bindings/r), so the image
# benchmarks the code you have. --build-arg DOUBLETRS_FROM=cran installs the
# CRAN release named by DOUBLETRS_VERSION instead.
ARG BASE=condaforge/miniforge3:25.3.1-0
FROM ${BASE}

COPY benchmark/container/environment.yml /opt/bench/environment.yml
RUN mamba env update -n base -f /opt/bench/environment.yml \
 && mamba clean -afy \
 && mamba list > /opt/bench/conda-lock.txt

ARG DOUBLETFINDER_SHA=1b244d8f0d54b4b1cb4365639931bbb16f01e1cd
ARG DOUBLETRS_VERSION=0.1.0
ARG DOUBLETRS_FROM=source
# Repo sources, used only with DOUBLETRS_FROM=source (the R package builds
# against the core crate by relative path).
COPY Cargo.toml Cargo.lock /opt/doublet-rs/
COPY src /opt/doublet-rs/src
COPY bindings/r /opt/doublet-rs/bindings/r
COPY benchmark/container/install.R /opt/bench/install.R
RUN DOUBLETFINDER_SHA=$DOUBLETFINDER_SHA DOUBLETRS_VERSION=$DOUBLETRS_VERSION \
    DOUBLETRS_FROM=$DOUBLETRS_FROM NOT_CRAN=true Rscript /opt/bench/install.R

# Same BLAS threading for both tools; doubletrs gets its threads explicitly.
ENV OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    DOUBLETFINDER_SHA=$DOUBLETFINDER_SHA
WORKDIR /work
