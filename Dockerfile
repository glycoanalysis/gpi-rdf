# gpi-rdf: glycan-protein interactions of PDB entries as RDF (GPI)
#   docker build -t gpi-rdf .
#   docker run --rm -v REPO:/repository:ro -v OUT:/out gpi-rdf \
#       batch --repository /repository --out /out --mode update --jobs 0
FROM mambaorg/micromamba:2.10.0-debian12-slim

# Debian security updates on top of the base image (perl-base, libgnutls30,
# libc6, liblzma5, libpam, ... were behind in 2.0.5). Only the OS packages
# change; the conda environment below is the same lock file as before.
USER root
RUN apt-get update \
 && apt-get -y upgrade \
 && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

# glycoanalysis/ProLIF#12: a residue may interact with itself, so the
# intramolecular interactions of a glycan are reachable through
# Fingerprint(ignore=...) instead of raising out of RDKit on a zero
# length vector. Atom pairs closer than 3 bonds are filtered out.
ARG PROLIF_COMMIT=20264c8b699d07c9e7313c5f419bf2f3abb1aabb

# exact conda-forge builds (docker/conda-lock-linux-64.txt, exported from an image
# built from environment.yml; see README "Updating the image")
COPY --chown=$MAMBA_USER:$MAMBA_USER docker/conda-lock-linux-64.txt /tmp/conda-lock.txt
RUN micromamba install -y -n base -f /tmp/conda-lock.txt \
 && micromamba clean --all --yes

ARG MAMBA_DOCKERFILE_ACTIVATE=1
# glycan-enabled ProLIF, pinned to a commit of glycoanalysis/ProLIF
RUN pip install --no-cache-dir --no-deps \
      "prolif @ https://github.com/glycoanalysis/ProLIF/archive/${PROLIF_COMMIT}.tar.gz"

COPY --chown=$MAMBA_USER:$MAMBA_USER pyproject.toml README.md /src/
COPY --chown=$MAMBA_USER:$MAMBA_USER src /src/src
RUN pip install --no-cache-dir --no-deps /src \
 && gpi-rdf --version \
 && python -c "import prolif, pdbfixer, openmm, gemmi, pyshacl; print('prolif', prolif.__version__)"

LABEL org.opencontainers.image.source="https://github.com/glycoanalysis/gpi-rdf" \
      org.opencontainers.image.description="Glycan-protein interactions of PDB entries as RDF (GPI)" \
      org.opencontainers.image.licenses="Apache-2.0"

ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 MPLBACKEND=Agg \
    GPI_PROLIF_VERSION=glycoanalysis/ProLIF@${PROLIF_COMMIT}
WORKDIR /tmp
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "gpi-rdf"]
CMD ["--help"]
