"""
Bioce Streamlit app: upload PDB ensemble + SAXS / HDX / XL data → Bayesian weights.

Run locally:
  streamlit run app.py
"""
from __future__ import annotations

import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st

from bioce_pipeline import PipelineConfig, run_full_pipeline
from scilifelab_theme import (
    AQUA,
    GRAPE,
    LIME,
    TEAL,
    apply_matplotlib_theme,
    inject_streamlit_theme,
    render_footer,
    render_header,
)
from structure_observables import _foxs_on_path, _HAS_BIOPYTHON, _pepsi_on_path

st.set_page_config(
    page_title="Bioce | SciLifeLab",
    layout="wide",
    initial_sidebar_state="expanded",
)
inject_streamlit_theme()
apply_matplotlib_theme()
render_header(
    "Bioce — Bayesian ensemble inference",
    "Upload PDB conformers and SAXS, HDX-MS, and/or XL-MS data to infer posterior ensemble weights.",
)

with st.sidebar:
    st.markdown(
        '<p style="color:#045C64;font-weight:700;font-size:0.85rem;margin-bottom:0;">'
        "SciLifeLab · Bioce</p>",
        unsafe_allow_html=True,
    )
    st.header("Sampling")
    iterations = st.slider("Stan iterations (total per chain)", 100, 3000, 400, 100)
    chains = st.slider("Chains", 1, 8, 2)
    njobs = st.slider("Parallel chains", 1, 8, 2)
    st.header("Modalities")
    use_saxs = st.checkbox("SAXS", value=True)
    use_hdx = st.checkbox("HDX-MS", value=False)
    use_xl = st.checkbox("XL-MS", value=False)
    xl_fp = st.checkbox("XL false-positive mixture", value=False, disabled=not use_xl)
    st.divider()
    st.markdown("**Dependencies**")
    st.write("FoXS:", "yes" if _foxs_on_path() else "no")
    st.write("Pepsi-SAXS:", "yes" if _pepsi_on_path() else "no")
    st.write("BioPython:", "yes" if _HAS_BIOPYTHON else "no")

st.subheader("Structure library")
pdb_uploads = st.file_uploader(
    "PDB files or .zip archive",
    type=["pdb", "zip"],
    accept_multiple_files=True,
    help="One file per conformer in the ensemble.",
)

col1, col2 = st.columns(2)

with col1:
    st.subheader("SAXS")
    saxs_file = st.file_uploader(
        "Experimental SAXS (.dat)",
        type=["dat", "txt", "csv"],
        disabled=not use_saxs,
        help="Columns: q, I, sigma (whitespace-separated).",
    )

with col2:
    st.subheader("HDX-MS")
    hdx_peptides = st.file_uploader(
        "Peptide definitions",
        type=["txt", "dat", "csv"],
        disabled=not use_hdx,
        help="One peptide per line: chain start_res end_res (e.g. A 10 25).",
    )
    hdx_exp = st.file_uploader(
        "Experimental uptake",
        type=["txt", "dat", "csv"],
        disabled=not use_hdx,
        help="Lines: uptake sigma — or pep_idx time uptake sigma for kinetics.",
    )

st.subheader("XL-MS")
xl_file = st.file_uploader(
    "Crosslink restraints",
    type=["txt", "dat"],
    disabled=not use_xl,
    help="res_i res_j z [d_max] [tau] — or chain_i res_i chain_j res_j z [d_max] [tau].",
)

with st.expander("File format help"):
    st.markdown(
        """
- **SAXS**: three columns `q`, `I`, `error` (same as bioce `fullBayesian.py`).
- **HDX peptides**: `chain start end` per line (1-based residue numbers).
- **HDX data**: `uptake sigma` per peptide (single time), flattened `uptake sigma` for peptide×time series, or `pep_idx time uptake sigma`.
- **XL**: `z=1` if the crosslink was observed. Distances are computed as Cα–Cα from each PDB.
- **HDX prediction** uses mean peptide SASA (Shrake–Rupley) as a solvent-exposure proxy—not full HDX kinetics.
        """
    )

run = st.button("Run inference", type="primary", use_container_width=True)

if run:
    if not pdb_uploads:
        st.error("Upload at least one PDB file or a .zip archive.")
        st.stop()
    if use_saxs and not saxs_file:
        st.error("SAXS enabled: upload an experimental curve.")
        st.stop()
    if use_hdx and (not hdx_peptides or not hdx_exp):
        st.error("HDX enabled: upload peptide definitions and experimental uptake.")
        st.stop()
    if use_xl and not xl_file:
        st.error("XL enabled: upload crosslink restraints.")
        st.stop()
    if use_saxs and not (_foxs_on_path() or _pepsi_on_path()):
        st.error("Install FoXS or Pepsi-SAXS on PATH for SAXS simulation from PDBs.")
        st.stop()
    if (use_hdx or use_xl) and not _HAS_BIOPYTHON:
        st.error("Install BioPython for HDX/XL from PDB (pip install biopython).")
        st.stop()
    if not (use_saxs or use_hdx or use_xl):
        st.error("Enable at least one modality.")
        st.stop()

    with tempfile.TemporaryDirectory(prefix="bioce_") as tmp:
        work = Path(tmp)
        config = PipelineConfig(
            work_dir=work,
            use_saxs=use_saxs,
            use_hdx=use_hdx,
            use_xl=use_xl,
            iterations=iterations,
            chains=chains,
            njobs=njobs,
            xl_fp_mixture=xl_fp,
        )
        if use_saxs:
            saxs_path = work / "experimental_saxs.dat"
            saxs_path.write_bytes(saxs_file.getvalue())
            config.saxs_experimental = saxs_path
        if use_hdx:
            config.hdx_peptide_lines = hdx_peptides.getvalue().decode().splitlines()
            config.hdx_exp_lines = hdx_exp.getvalue().decode().splitlines()
        if use_xl:
            config.xl_restraint_lines = xl_file.getvalue().decode().splitlines()

        with st.status("Running pipeline…", expanded=True) as status:
            try:
                st.write("Extracting PDBs and computing observables…")
                result = run_full_pipeline(pdb_uploads, config)
                status.update(label="Done", state="complete")
            except Exception as exc:
                status.update(label="Failed", state="error")
                st.exception(exc)
                st.stop()

        m1, m2, m3, m4 = st.columns(4)
        if result.saxs_chi2 is not None:
            m1.metric("SAXS χ²", f"{result.saxs_chi2:.3f}")
        if result.jsd is not None:
            m2.metric("JSD", f"{result.jsd:.4f}")
        if result.hdx_rmse is not None:
            m3.metric("HDX RMSE", f"{result.hdx_rmse:.4f}")
        if result.xl_mean_psat is not None:
            m4.metric("Mean XL p(sat)", f"{result.xl_mean_psat:.3f}")

        st.subheader("Posterior mean weights")
        df = pd.DataFrame(result.tables["weights"])
        st.dataframe(df, use_container_width=True)
        fig, ax = plt.subplots(figsize=(8, 3))
        colors = [TEAL if w == df["weight"].max() else LIME for w in df["weight"]]
        ax.bar(df["structure"], df["weight"], color=colors, edgecolor=TEAL, linewidth=0.6)
        ax.set_ylabel("Weight")
        ax.set_facecolor("#FAFCFA")
        ax.grid(axis="y", linestyle="--", alpha=0.5)
        ax.tick_params(axis="x", rotation=45)
        plt.tight_layout()
        st.pyplot(fig)
        plt.close(fig)

        hdx_plot_keys = [k for k in result.plots if k.startswith("hdx_") and str(result.plots[k]).endswith(".png")]
        if hdx_plot_keys:
            st.subheader("HDX-MS diagnostics")
            for key in sorted(hdx_plot_keys):
                caption = key.replace("hdx_", "").replace("_", " ").title()
                st.image(str(result.plots[key]), caption=caption)

        if "saxs_fit" in result.plots:
            st.subheader("SAXS fit")
            curve = np.genfromtxt(result.plots["saxs_fit"])
            fig2, ax2 = plt.subplots(figsize=(7, 4))
            ax2.errorbar(
                curve[:, 0], curve[:, 1], yerr=curve[:, 3],
                fmt="o", ms=3, color=GRAPE, ecolor=AQUA, label="Experiment", alpha=0.85,
            )
            ax2.plot(
                curve[:, 0], curve[:, 2], "-", color=TEAL,
                label="Weighted model", lw=2,
            )
            ax2.set_xlabel("q (Å⁻¹)")
            ax2.set_ylabel("I(q)")
            ax2.legend(frameon=True)
            ax2.set_facecolor("#FAFCFA")
            ax2.set_yscale("log")
            st.pyplot(fig2)
            plt.close(fig2)

        for key, path in result.plots.items():
            if path.suffix == ".png" and not key.startswith("hdx_"):
                st.image(str(path), caption=key)

        if "xl_psat" in result.tables:
            st.subheader("XL satisfaction probability (posterior mean)")
            psat = result.tables["xl_psat"]
            fig_xl, ax_xl = plt.subplots(figsize=(7, 2.8))
            ax_xl.plot(psat, color=TEAL, marker="o", markersize=5, markerfacecolor=LIME)
            ax_xl.fill_between(range(len(psat)), psat, alpha=0.2, color=AQUA)
            ax_xl.set_ylim(0, 1)
            ax_xl.set_xlabel("Crosslink index")
            ax_xl.set_ylabel("p(satisfied)")
            ax_xl.set_facecolor("#FAFCFA")
            ax_xl.grid(axis="y", linestyle="--", alpha=0.5)
            st.pyplot(fig_xl)
            plt.close(fig_xl)

        st.download_button(
            "Download weights CSV",
            df.to_csv(index=False).encode(),
            file_name="bayesian_weights.csv",
            mime="text/csv",
        )

render_footer()
