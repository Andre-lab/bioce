# Bioce Streamlit app for SciLifeLab Serve (or local Docker).
# Default linux/amd64: PyStan/httpstan and pyausaxs wheels are x86-64;
# pyausaxs needs GLIBC >= 2.35 (Ubuntu 22.04+). Serve runs amd64.
ARG TARGETPLATFORM=linux/amd64
FROM --platform=$TARGETPLATFORM condaforge/miniforge3:25.3.0-3

WORKDIR /app
COPY . /app

RUN mamba env create -f serve/environment.yml && mamba clean -ay
SHELL ["mamba", "run", "-n", "bioce-serve", "/bin/bash", "-c"]

# Pepsi-SAXS (Linux amd64), vendored at serve/bin/Pepsi-SAXS
RUN test -x /app/serve/bin/Pepsi-SAXS \
    && install -m 0755 /app/serve/bin/Pepsi-SAXS /usr/local/bin/Pepsi-SAXS

# SAXS default: pyausaxs (pip). Pepsi-SAXS is on PATH as an optional backend.
# FoXS can still be added separately if desired.

ENV PATH="/usr/local/bin:/opt/conda/envs/bioce-serve/bin:$PATH"
ENV PYTHONPATH=/app

EXPOSE 8501
HEALTHCHECK CMD curl --fail http://localhost:8501/_stcore/health || exit 1

CMD ["streamlit", "run", "app.py", \
     "--server.port=8501", \
     "--server.address=0.0.0.0", \
     "--server.headless=true", \
     "--browser.gatherUsageStats=false"]
