# syntax=docker/dockerfile:1.7
# Two stages on the same slim Python base (one base image on the server's local disk):
#   build    gffread (official prebuilt binary, checksum-pinned) and the Python packages in a
#            virtualenv, without pip/setuptools and without pysam's compile-only sources;
#   runtime  the base image plus those two, the API and gene_corpus. No compiler anywhere.

FROM python:3.11-slim-bookworm AS build

# gffread 0.12.9: first release with -u (whole transcript span), used by the "genomic" download.
# Remote ADD files are not unpacked; the checksum is verified before the layer is used.
ADD --checksum=sha256:3effcbb3ccf5a76305887df0d39feb69160aed6091e42f173bb0ebf422f18d17 \
    https://github.com/gpertea/gffread/releases/download/v0.12.9/gffread-0.12.9.Linux_x86_64.tar.gz \
    /tmp/gffread.tar.gz
RUN tar -xzf /tmp/gffread.tar.gz -C /tmp \
    && install -m 0755 /tmp/gffread-0.12.9.Linux_x86_64/gffread /usr/local/bin/gffread \
    && help="$(gffread -h 2>&1 || true)" \
    && for opt in -x -w -y -W -u; do \
           printf '%s\n' "$help" | grep -qE -- "(^|[[:space:]])${opt}([[:space:]]|$)" \
               || { echo "gffread lacks ${opt}"; exit 1; }; \
       done \
    && printf '%s\n' "$help" | grep -qF -- '--w-add'

COPY api/requirements.txt /tmp/requirements.txt
RUN python -m venv /opt/venv \
    && /opt/venv/bin/pip install --no-cache-dir -r /tmp/requirements.txt \
    && /opt/venv/bin/pip uninstall -y -q pip setuptools \
    && site=/opt/venv/lib/python3.11/site-packages \
    && rm -rf "$site/pysam/include" \
    && find "$site/pysam" -type f \( -name '*.c' -o -name '*.h' -o -name '*.pyx' -o -name '*.pxd' \) -delete


FROM python:3.11-slim-bookworm

ENV PYTHONUNBUFFERED=1
ENV DEBIAN_FRONTEND=noninteractive
ENV PYTHONPATH=/home/appuser
ENV PATH=/opt/venv/bin:$PATH

ARG USER_ID=1000
ARG GROUP_ID=1000

RUN groupadd -g ${GROUP_ID} appuser && \
    useradd --create-home --shell /bin/bash -u ${USER_ID} -g ${GROUP_ID} appuser && \
    chown -R appuser:appuser /home/appuser

# Runtime libs for pysam (htslib) + ca-certs for NCBI HTTPS.
RUN apt-get update && apt-get install -y --no-install-recommends \
        libcurl4 \
        libssl3 \
        zlib1g \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY --from=build /usr/local/bin/gffread /usr/local/bin/gffread
COPY --from=build /opt/venv /opt/venv

WORKDIR /home/appuser/app

# Build context is the repository root.
COPY api/ .
COPY gene_corpus /home/appuser/gene_corpus

USER appuser

EXPOSE 5000

# /health answers 503 when the published index cannot be opened, so an unhealthy container is
# visible to `docker ps` and to the orchestrator.
HEALTHCHECK --interval=30s --timeout=10s --start-period=60s --retries=3 \
    CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:5000/health', timeout=8)" || exit 1

CMD ["gunicorn", "-k", "uvicorn.workers.UvicornWorker", "-w", "2", "-b", "0.0.0.0:5000", "--timeout", "900", "--graceful-timeout", "50", "--max-requests", "5000", "--max-requests-jitter", "500", "--log-level", "info", "--access-logfile", "-", "--error-logfile", "-", "--capture-output", "main:app"]
