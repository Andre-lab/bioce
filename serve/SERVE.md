# Deploying Bioce on SciLifeLab Serve

1. Register at [SciLifeLab Serve](https://serve.scilifelab.se/) and create a **Project**.
2. Build and push the Docker image (or let Serve build from this repo):

```bash
docker build -f serve/Dockerfile -t bioce-app .
docker run -p 8501:8501 bioce-app
```

3. In Serve, create an app of type **Streamlit**, point to this image, port **8501**.

## FoXS / SAXS

SAXS simulation from PDBs requires **FoXS** (ATSAS) or **Pepsi-SAXS** on `PATH`. The default Dockerfile does not install ATSAS; add it to the image or run **HDX + XL only** until FoXS is available.

## Example uploads

See `serve/examples/` for HDX peptide list, uptake, and XL restraint templates. Use your own PDB ensemble and SAXS `.dat` file (same format as bioce `data/16_extrap_5concs-10p.dat`).

## Resource hints

- Limit conformers (e.g. ≤ 30) and use moderate Stan settings in the sidebar.
- First run compiles Stan models (several minutes).

Documentation: [Serve user guide](https://serve.scilifelab.se/docs/)
