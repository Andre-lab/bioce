# Bioce Streamlit app for SciLifeLab Serve (or local Docker)
FROM condaforge/mambaforge:24.7.1-0

WORKDIR /app
COPY . /app

RUN mamba env create -f serve/environment.yml && mamba clean -ay
SHELL ["mamba", "run", "-n", "bioce-serve", "/bin/bash", "-c"]

# Optional: install ATSAS FoXS for SAXS (uncomment if your image may fetch ATSAS)
# RUN apt-get update && apt-get install -y wget && \
#     wget -q https://www.bioisis.net/download/ATSAS/atsas-3.2.1-1_amd64.deb && \
#     apt-get install -y ./atsas-3.2.1-1_amd64.deb || true

ENV PATH="/opt/conda/envs/bioce-serve/bin:$PATH"
ENV PYTHONPATH=/app

EXPOSE 8501
HEALTHCHECK CMD curl --fail http://localhost:8501/_stcore/health || exit 1

CMD ["streamlit", "run", "app.py", \
     "--server.port=8501", \
     "--server.address=0.0.0.0", \
     "--server.headless=true", \
     "--browser.gatherUsageStats=false"]
