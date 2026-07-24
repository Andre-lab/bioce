# Deploying Bioce on SciLifeLab Serve

1. Register at [SciLifeLab Serve](https://serve.scilifelab.se/) and create a **Project**.
2. Build and push the Docker image (or let Serve build from this repo).

The image is **linux/amd64** (required by Serve, PyStan/httpstan, and pyausaxs). On Apple Silicon the build uses emulation and is slower; that is expected. PyStan is installed from **pip** so httpstan includes the `stanc` compiler (the conda-forge httpstan package does not).

```bash
docker build --platform linux/amd64 -f serve/Dockerfile -t bioce-app .
docker run --platform linux/amd64 -p 8501:8501 bioce-app
```

3. In Serve, create an app of type **Streamlit**, point to this image, port **8501**.

## SAXS backends

The Serve image installs **[pyausaxs](https://pypi.org/project/pyausaxs/)** as the default SAXS calculator ([Debye scattering](https://github.com/AUSAXS/pyAUSAXS/blob/master/examples/1_debye_scattering.py) on the experimental q-grid; no per-structure fit).

**Pepsi-SAXS** (Linux amd64) is bundled from `serve/bin/Pepsi-SAXS` onto `PATH` as an optional backend. A macOS binary may live at `serve/Pepsi-SAXS.macos` for local use; it is not used in the Docker image.

In the Streamlit sidebar, choose among installed calculators under **SAXS calculator**. Optional calculator parameters are in a collapsed expander. Default preference is pyausaxs, then FoXS, then Pepsi-SAXS. CLI / env override: `BIOCE_SAXS_BACKEND=ausaxs|foxs|pepsi`.

## Example uploads

See `serve/examples/` for HDX peptide list, uptake, and XL restraint templates. Use your own PDB ensemble and SAXS `.dat` file (same format as bioce `data/16_extrap_5concs-10p.dat`).

## Resource hints

- Limit conformers (e.g. ≤ 30) and use moderate Stan settings in the sidebar.
- First run compiles Stan models (several minutes).

Documentation: [Serve user guide](https://serve.scilifelab.se/docs/)
