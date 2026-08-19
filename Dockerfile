# Built for linux/amd64 — on Apple Silicon Macs, build/run with:
#   docker build --platform linux/amd64 -t snv-caller-benchmark .
#   docker run --platform linux/amd64 -v $(pwd)/results:/pipeline/results snv-caller-benchmark
# (Strelka2/LoFreq bioconda builds are x86_64-only; Docker Desktop emulates
# this fine via Rosetta, just slower than a native build.)

FROM condaforge/mambaforge:23.3.1-1

WORKDIR /pipeline

COPY environment.yml .
COPY envs/strelka.yml envs/strelka.yml
RUN mamba env create -f environment.yml \
    && mamba env create -f envs/strelka.yml \
    && mamba clean -afy

# Activate the main env for every subsequent RUN/CMD
SHELL ["mamba", "run", "-n", "snv-benchmark", "/bin/bash", "-c"]

COPY . .

ENTRYPOINT ["mamba", "run", "-n", "snv-benchmark", "snakemake", "--cores", "4"]
