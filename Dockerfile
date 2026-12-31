# syntax=docker/dockerfile:1.6

FROM mambaorg/micromamba:1.5.8-jammy

LABEL maintainer="Brown Beckley <brownbeckley94@gmail.com>"
LABEL description="EnteroScope - Unified Enterobacter cloacae complex surveillance pipeline"
LABEL org.opencontainers.image.source="https://github.com/bbeckley-hub/enteroscope"
LABEL org.opencontainers.image.licenses="MIT"
LABEL org.opencontainers.image.title="enteroscope"

USER root

# --- System dependencies ------------------------------------------------------
RUN apt-get update && apt-get install -y --no-install-recommends \
        procps \
        jq \
        git \
        ca-certificates \
        perl \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/enteroscope

# --- Copy environment spec FIRST so code edits don't invalidate the env layer -
COPY environment.yml /opt/enteroscope/environment.yml

# --- Create the env with BuildKit cache --------------------------------------
RUN --mount=type=cache,target=/opt/conda/pkgs \
    --mount=type=cache,target=/root/.mamba/pkgs \
    micromamba create -y -n enteroscope \
        --file /opt/enteroscope/environment.yml \
        --no-rc --no-env

# --- Copy the project ---------------------------------------------------------
# The build context MUST already contain every database under
# enteroscope/modules/*/ (see Pre-flight check below).
COPY . /opt/enteroscope/

# --- Ensure scripts are executable -------------------------------------------
RUN chmod -R a+rX /opt/enteroscope/enteroscope/modules/ && \
    find /opt/enteroscope/enteroscope/modules/ -type f \
        \( -name "*.py" -o -name "*.pl" -o -name "*.sh" \) \
        -exec chmod a+x {} \;

# --- Use the env as the default shell for subsequent RUN commands ------------
SHELL ["micromamba", "run", "-n", "enteroscope", "/bin/bash", "-c"]

# --- Editable install --------------------------------------------------------
RUN pip install --no-deps --no-build-isolation -e /opt/enteroscope

# --- abricate's own bundled dbs (offline; unpacks bundled data only) ---------
RUN abricate --setupdb

# --- STRICT database presence checks -----------------------------------------
# Everything is baked from the build context — NO downloads at build time.
# Any missing database fails the build immediately so the image is never
# shipped in a half-working state.
RUN set -e; \
    echo "=== Verifying local databases ==="; \
    \
    AMR_DB=/opt/enteroscope/enteroscope/modules/amr_module/data/amrfinder_db; \
    if [ ! -d "$AMR_DB" ] || [ -z "$(ls -A "$AMR_DB" 2>/dev/null)" ]; then \
        echo "[ERROR] AMRFinderPlus DB missing: $AMR_DB"; \
        echo "        Expected layout: $AMR_DB/YYYY-MM-DD.D/"; \
        echo "        Fix: run  enteroscope --update-amr-db  in your local tree"; \
        echo "        then re-build."; \
        exit 1; \
    fi; \
    AMR_VER=$(ls "$AMR_DB" | head -1); \
    echo "[OK] AMRFinderPlus DB present (version: $AMR_VER)"; \
    \
    MLST_DIR=/opt/enteroscope/enteroscope/modules/mlst_module/db/pubmlst/ecloacae; \
    if [ ! -d "$MLST_DIR" ] || [ -z "$(ls -A "$MLST_DIR" 2>/dev/null)" ]; then \
        echo "[ERROR] MLST ecloacae scheme missing: $MLST_DIR"; \
        echo "        Fix: run  enteroscope --pull-mlst-db  in your local tree"; \
        echo "        or  enteroscope --update-mlst-db  (with PubMLST API key)"; \
        echo "        then re-build."; \
        exit 1; \
    fi; \
    echo "[OK] MLST ecloacae scheme present ($(ls "$MLST_DIR" | wc -l) file(s))"; \
    \
    MLST_BIN=/opt/enteroscope/enteroscope/modules/mlst_module/bin/mlst; \
    if [ ! -f "$MLST_BIN" ]; then \
        echo "[ERROR] MLST perl script missing: $MLST_BIN"; \
        echo "        Fix: re-run  enteroscope --pull-mlst-db  locally."; \
        exit 1; \
    fi; \
    echo "[OK] MLST perl binary present"; \
    \
    MLST_BLAST=/opt/enteroscope/enteroscope/modules/mlst_module/db/blast; \
    if [ ! -d "$MLST_BLAST" ] || [ -z "$(ls -A "$MLST_BLAST" 2>/dev/null)" ]; then \
        echo "[WARN] MLST blast DB missing: $MLST_BLAST"; \
        echo "       MLST typing will fail at runtime unless you rebuild it."; \
        echo "       Fix (locally, before next build):"; \
        echo "         cd enteroscope/modules/mlst_module && \\"; \
        echo "         MLST_DATADIR=db perl scripts/mlst-make_blast_db"; \
    else \
        echo "[OK] MLST blast DB present"; \
    fi; \
    \
    MGE_DB=/opt/enteroscope/enteroscope/modules/mge_module/mobileOG-db; \
    if [ ! -f "$MGE_DB/beatrix-1-6_v1_all/mobileOG-db-beatrix-1.6.dmnd" ]; then \
        echo "[ERROR] mobileOG-db missing: $MGE_DB/beatrix-1-6_v1_all/mobileOG-db-beatrix-1.6.dmnd"; \
        echo "        Fix: run  enteroscope --pull-mge-db  in your local tree"; \
        echo "        then re-build."; \
        exit 1; \
    fi; \
    echo "[OK] mobileOG-db present"; \
    \
    HSP60_DB=/opt/enteroscope/enteroscope/modules/hsp60_module/data/database.fasta; \
    if [ ! -f "$HSP60_DB" ]; then \
        echo "[ERROR] hsp60 reference DB missing: $HSP60_DB"; \
        exit 1; \
    fi; \
    echo "[OK] hsp60 reference DB present"; \
    \
    echo "=== All required databases present in build context ==="

# --- Sanity check: CLI is wired up -------------------------------------------
RUN enteroscope --version

# --- Reset shell for useradd -------------------------------------------------
SHELL ["/bin/bash", "-c"]

# --- Non-root user ------------------------------------------------------------
RUN groupadd -g 1000 enteroscope 2>/dev/null || true && \
    useradd -u 1000 -g 1000 -m -s /bin/bash enteroscope 2>/dev/null || true && \
    chown -R 1000:1000 /opt/enteroscope

# --- Runtime environment ------------------------------------------------------
ENV HOME=/tmp
ENV MAMBA_ROOT_PREFIX=/opt/conda
ENV ENTEROSCOPE_TMPDIR=/tmp

# --- Inline entrypoint --------------------------------------------------------
# Sets up conda activation (PATH, LD_LIBRARY_PATH, CONDA_PREFIX) that
# bioconda binaries (amrfinder, diamond, blastn, prodigal, fastANI) need
# at runtime. Also prepends `enteroscope` if the first arg starts with `-`,
# so `docker run image -i x.fna -o out` works directly.
RUN printf '%s\n' \
    '#!/bin/bash' \
    'set -e' \
    'export CONDA_PREFIX=/opt/conda/envs/enteroscope' \
    'export CONDA_DEFAULT_ENV=enteroscope' \
    'export PATH=${CONDA_PREFIX}/bin:${PATH}' \
    'export LD_LIBRARY_PATH=${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}' \
    'if [ $# -gt 0 ] && [ "${1#-}" != "$1" ]; then' \
    '    set -- enteroscope "$@"' \
    'fi' \
    'exec "$@"' \
    > /usr/local/bin/entrypoint.sh \
    && chmod +x /usr/local/bin/entrypoint.sh

USER 1000:1000

ENTRYPOINT ["/usr/local/bin/entrypoint.sh"]
CMD ["enteroscope", "-h"]
