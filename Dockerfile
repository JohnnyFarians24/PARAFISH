# Debian 12 (bookworm) with micromamba, pinned by tag and by digest (pinned on 2026-12-18).
# The micromamba 2.x images name Debian 12 "debian12-slim"; there is no 2.x "bookworm-slim" tag.
FROM mambaorg/micromamba:2.10.0-debian12-slim@sha256:bd7f1077166c1c71e9375a0e54835f151d5f216b96301b75f888c53c46d8e78b

LABEL maintainer="PARAFISH Platform"
LABEL description="Metabarcoding pipeline for fish parasites"

ENV PYTHONDONTWRITEBYTECODE=1
ENV PYTHONUNBUFFERED=1
# Dash listens on 127.0.0.1 unless HOST is set, which is unreachable from outside the container.
ENV HOST=0.0.0.0
# Paths in .env that exist only on the computer outside are not used in here (core/config.py).
ENV PARAFISH_IN_CONTAINER=1

USER root

# Only what the code calls outside the Conda environment: bsdtar extracts RAR uploads
# (ui/callbacks_samples.py). Java, FastTree, curl and wget come from Conda.
# The base image is pinned, so its Debian packages stay as they were that day: "upgrade" brings
# Debian's security fixes. The scientific tools are not Debian's, and do not change with it.
RUN apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get upgrade -y --no-install-recommends \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends libarchive-tools \
    && rm -rf /var/lib/apt/lists/*

# The app runs as the base image's unprivileged mambauser, moved to the host user's UID/GID
# so that files written to the mounted volumes belong to that user (1000 is the first user
# on Linux and WSL). Done before the environment is installed, so nothing has to be chowned.
ARG PARAFISH_UID=1000
ARG PARAFISH_GID=1000
RUN groupmod -g "$PARAFISH_GID" "$MAMBA_USER" \
    && usermod -u "$PARAFISH_UID" -g "$PARAFISH_GID" "$MAMBA_USER" \
    && chown -R "$MAMBA_USER:$MAMBA_USER" "$MAMBA_ROOT_PREFIX" "/home/$MAMBA_USER" \
    && mkdir -p /app /opt/Trimmomatic /data/silva /data/pr2 /data/bold_db /data/blast_db /data/taxdump /data/packages /data/refs /data/runs /data/config /data/reads \
    && chown "$MAMBA_USER:$MAMBA_USER" /app /opt/Trimmomatic /data /data/silva /data/pr2 /data/bold_db /data/blast_db /data/taxdump /data/packages /data/refs /data/runs /data/config
ENV MAMBA_USER_ID=$PARAFISH_UID
ENV MAMBA_USER_GID=$PARAFISH_GID

USER $MAMBA_USER

# Tools and libraries from the lock, never from a fresh solve (see environment.yml).
# MAFFT's dash_client is left out: it is only for "mafft --dash", which asks a remote server
# and PARAFISH never uses, and it was built with a Go version that has known vulnerabilities.
COPY --chown=$MAMBA_USER:$MAMBA_USER conda-lock.yml /tmp/conda-lock.yml
# The licence texts are in the package cache, which "clean" deletes; most of these licences ask
# for their text to go with the program (plan 7.4, THIRD_PARTY_LICENSES.md), so they are kept.
RUN micromamba install -y -n base -f /tmp/conda-lock.yml \
    && rm "$MAMBA_ROOT_PREFIX/libexec/mafft/dash_client" \
    && L="$MAMBA_ROOT_PREFIX/share/third-party-licences" && mkdir -p "$L" \
    && find "$MAMBA_ROOT_PREFIX/pkgs" -type d -path "*/info/licenses" \
       | while read -r D; do P="${D%/info/licenses}"; cp -r "$D" "$L/${P##*/}"; done \
    && test -f "$(ls "$L"/vsearch-*/LICENSE.txt)" \
    && micromamba clean -afy
ENV PATH="$MAMBA_ROOT_PREFIX/bin:$PATH"
# The environment is reached through PATH, as in the previous image, and not activated by
# the entrypoint: Dash ignores HOST whenever CONDA_PREFIX is set (plotly/dash#3069) and
# would listen on 127.0.0.1, unreachable from outside the container.
ENV MAMBA_SKIP_ACTIVATE=1

COPY --chown=$MAMBA_USER:$MAMBA_USER requirements.lock /tmp/requirements.lock
RUN pip install --no-cache-dir --require-hashes -r /tmp/requirements.lock

# Stable paths for the Trimmomatic JAR and adapters expected by core/config.py. Bioconda
# installs them under a versioned folder, so it is located with a glob.
RUN J=$(ls "$MAMBA_ROOT_PREFIX"/share/trimmomatic*/trimmomatic*.jar | head -1) \
    && ln -sf "$J" /opt/Trimmomatic/trimmomatic.jar \
    && ln -sfn "$(dirname "$J")/adapters" /opt/Trimmomatic/adapters \
    && test -f /opt/Trimmomatic/adapters/TruSeq3-PE.fa

WORKDIR /app
# The image has no .git folder; the commit is passed at build time for the run record
# (docker build --build-arg PARAFISH_COMMIT=$(git rev-parse HEAD) .). Declared after every
# dependency layer, so a new commit only rebuilds the code layer below.
ARG PARAFISH_COMMIT=unknown
ENV PARAFISH_COMMIT=$PARAFISH_COMMIT
COPY --chown=$MAMBA_USER:$MAMBA_USER . /app
# Plan 3.3: "docker compose exec parafish parafish check". A small script and not a pip install,
# which would change the environment that docker/env-manifest.txt describes at every version.
RUN printf '#!%s/bin/python\nimport sys\n\nsys.path.insert(0, "/app")\nfrom core.cli import main\n\nsys.exit(main())\n' "$MAMBA_ROOT_PREFIX" > "$MAMBA_ROOT_PREFIX/bin/parafish" \
    && chmod +x "$MAMBA_ROOT_PREFIX/bin/parafish" \
    && (cd /tmp && parafish --version)

EXPOSE 8050
HEALTHCHECK --interval=30s --timeout=10s --start-period=60s --retries=3 \
  CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8050/health', timeout=5)"
# Plan 4.2: gunicorn, not the Flask development server (wsgi.py, gunicorn.conf.py).
# `python app.py` stays for local development.
CMD ["gunicorn", "--config", "gunicorn.conf.py", "wsgi:server"]
