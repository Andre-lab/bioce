"""
Bioce Streamlit app: upload PDB ensemble + SAXS / HDX / XL data → Bayesian weights.

Run locally:
  streamlit run app.py
"""
from __future__ import annotations

import tempfile
from pathlib import Path
from typing import Optional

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
from structure_observables import (
    SaxsCalcOptions,
    _HAS_BIOPYTHON,
    _saxs_backend_available,
    list_available_saxs_backends,
)

# Hover tooltips (?) for result metrics and plots
RESULT_TOOLTIPS = {
    "metric_saxs_chi2": (
        "Goodness-of-fit of the ensemble-weighted SAXS curve to the experiment "
        "(after intensity normalisation used in the Stan model). Lower is better."
    ),
    "metric_jsd": (
        "Jensen–Shannon distance summarizing how much posterior weight samples "
        "spread around the posterior mean weights. Lower means a more stable ensemble."
    ),
    "metric_hdx_rmse": (
        "Root-mean-square error between experimental HDX uptake and the prediction "
        "from posterior mean weights × SimulatedHDX. Lower is better."
    ),
    "metric_xl_psat": (
        "Average over restraints of the posterior mean probability that each "
        "crosslink distance restraint is satisfied."
    ),
    "weights_bar": (
        "Posterior mean population weight of each conformer (simplex: weights sum to 1). "
        "The tallest bar is highlighted; use with the MCMC marginals below to judge uncertainty."
    ),
    "saxs_fit": (
        "Experimental I(q) with error bars versus the ensemble-weighted model intensity "
        "(posterior mean weights × scale). Log scale emphasizes the decay of the SAXS profile."
    ),
    "weights": (
        "Marginal posterior histograms of conformer weights from MCMC (pooled chains). "
        "Broad or multi-peaked histograms indicate uncertainty or poor chain mixing."
    ),
    "scale": (
        "Marginal posterior of the SAXS intensity scale factor. Values are in the "
        "normalised intensity units used by the Stan model (experimental and simulated "
        "curves are rescaled so scale is typically near 1)."
    ),
    "xl_psat": (
        "Posterior mean satisfaction probability for each XL restraint (0–1). "
        "High values mean the ensemble is compatible with that crosslink; low values "
        "flag violated or poorly explained restraints."
    ),
    "hdx_heatmap": (
        "Experimental deuterium uptake as a peptide × labeling-time heatmap "
        "(fraction exchanged). Shows which regions exchange quickly or stay protected."
    ),
    "hdx_kinetics": (
        "Uptake versus labeling time for individual peptides (kinetic curves). "
        "Steep rises indicate fast exchange; flat low curves indicate protection."
    ),
    "hdx_sequence_map": (
        "Uptake projected onto the protein sequence at each labeling time, "
        "highlighting protected versus exposed sequence stretches."
    ),
    "hdx_obs_vs_pred": (
        "Scatter of experimental uptake versus ensemble-weighted model prediction. "
        "Points near the diagonal indicate a good HDX fit under the inferred weights."
    ),
    "hdx_residual_map": (
        "Peptide × time map of residuals (observed − predicted uptake). "
        "Systematic patches of large residuals mark regions the ensemble explains poorly."
    ),
    "hdx_domain_rmse": (
        "HDX root-mean-square error broken down by domain (or sequence block). "
        "Useful to see whether misfit is localised to particular regions."
    ),
}

_HDX_PLOT_TITLES = {
    "hdx_heatmap": "Uptake heatmap",
    "hdx_kinetics": "Kinetic curves",
    "hdx_sequence_map": "Sequence map",
    "hdx_obs_vs_pred": "Observed vs predicted",
    "hdx_residual_map": "Residual map",
    "hdx_domain_rmse": "Domain RMSE",
}

_STAN_PLOT_TITLES = {
    "weights": "Weight posterior marginals",
    "scale": "Scale posterior marginal",
}


def _heading(title: str, tooltip_key: Optional[str] = None, tooltip: Optional[str] = None) -> None:
    """Section/plot title with a Streamlit ? tooltip when supported."""
    help_text = tooltip
    if help_text is None and tooltip_key is not None:
        help_text = RESULT_TOOLTIPS.get(tooltip_key)
    try:
        st.subheader(title, help=help_text)
    except TypeError:
        st.subheader(title)
        if help_text:
            st.caption(help_text)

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
    iterations = st.slider("Stan iterations (total per chain)", 100, 3000, 1000, 100)
    chains = st.slider("Chains", 1, 8, 4)
    njobs = st.slider("Parallel chains", 1, 8, 4)
    st.header("Modalities")
    use_saxs = st.checkbox("SAXS", value=True)
    use_hdx = st.checkbox("HDX-MS", value=False)
    use_xl = st.checkbox("XL-MS", value=False)
    xl_fp = st.checkbox("XL false-positive mixture", value=False, disabled=not use_xl)

    saxs_backends = list_available_saxs_backends()
    saxs_backend_key = None
    saxs_options = SaxsCalcOptions()
    if use_saxs:
        st.subheader("SAXS calculator")
        if saxs_backends:
            labels = [label for _, label in saxs_backends]
            choice = st.radio(
                "Calculator",
                options=labels,
                index=0,
                help="Only installed calculators are listed.",
            )
            saxs_backend_key = next(key for key, label in saxs_backends if label == choice)
            with st.expander("SAXS calculator parameters", expanded=False):
                if saxs_backend_key == "ausaxs":
                    st.caption(
                        "Uses pyausaxs Debye scattering "
                        "(shared solvent settings; no per-structure fit to data)."
                    )
                    exv = st.selectbox(
                        "Excluded-volume model",
                        options=["grid", "simple", "fraser", "none"],
                        index=0,
                        help=(
                            "grid = default; simple = AUSAXS paper default; "
                            "fraser ≈ FoXS/CRYSOL; none = raw Debye (debye_raw)."
                        ),
                    )
                    hydrate = st.checkbox("Add hydration shell", value=True)
                    implicit_h = st.checkbox("Implicit hydrogens", value=True)
                    saxs_options = SaxsCalcOptions(
                        ausaxs_exv=exv,
                        ausaxs_hydrate=hydrate,
                        ausaxs_implicit_hydrogens=implicit_h,
                    )
                elif saxs_backend_key == "pepsi":
                    pepsi_hyd = st.checkbox("Add hydrogens (-hyd)", value=False)
                    use_n = st.checkbox("Set expansion order (-n)", value=False)
                    expansion = st.number_input(
                        "Expansion order",
                        min_value=1,
                        max_value=50,
                        value=15,
                        disabled=not use_n,
                    )
                    st.caption(
                        "Solvent-parameter grid (defaults freeze dp/r0 for ensembles). "
                        "Default dp=0.03 adds a small hydration contrast."
                    )
                    c1, c2 = st.columns(2)
                    with c1:
                        dp_min = st.number_input("dp_min", value=0.03, format="%.3f")
                        dp_max = st.number_input("dp_max", value=0.03, format="%.3f")
                        dp_n = st.number_input("dp_N", min_value=1, value=1, step=1)
                    with c2:
                        r0_min = st.number_input("r0_min_factor", value=1.0, format="%.3f")
                        r0_max = st.number_input("r0_max_factor", value=1.0, format="%.3f")
                        r0_n = st.number_input("r0_N", min_value=1, value=1, step=1)
                    saxs_options = SaxsCalcOptions(
                        pepsi_hydrate=pepsi_hyd,
                        pepsi_expansion_order=int(expansion) if use_n else None,
                        pepsi_dp_min=float(dp_min),
                        pepsi_dp_max=float(dp_max),
                        pepsi_dp_n=int(dp_n),
                        pepsi_r0_min_factor=float(r0_min),
                        pepsi_r0_max_factor=float(r0_max),
                        pepsi_r0_n=int(r0_n),
                    )
                elif saxs_backend_key == "foxs":
                    st.caption("FoXS c1 / c2 fit ranges")
                    c1, c2 = st.columns(2)
                    with c1:
                        min_c1 = st.number_input("min_c1", value=0.99, format="%.3f")
                        max_c1 = st.number_input("max_c1", value=1.05, format="%.3f")
                    with c2:
                        min_c2 = st.number_input("min_c2", value=-2.0, format="%.3f")
                        max_c2 = st.number_input("max_c2", value=4.0, format="%.3f")
                    saxs_options = SaxsCalcOptions(
                        foxs_min_c1=float(min_c1),
                        foxs_max_c1=float(max_c1),
                        foxs_min_c2=float(min_c2),
                        foxs_max_c2=float(max_c2),
                    )
        else:
            st.warning("No SAXS calculator found (pyausaxs / FoXS / Pepsi-SAXS).")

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
    st.subheader("XL-MS")
    xl_file = st.file_uploader(
        "Crosslink restraints",
        type=["txt", "dat"],
        disabled=not use_xl,
        help="res_i res_j z [d_max] [tau] — or chain_i res_i chain_j res_j z [d_max] [tau].",
    )

st.subheader("HDX-MS")
hdx_col1, hdx_col2 = st.columns(2)
with hdx_col1:
    hdx_peptides = st.file_uploader(
        "Peptide definitions",
        type=["txt", "dat", "csv"],
        disabled=not use_hdx,
        help="One peptide per line: chain start_res end_res (e.g. A 10 25).",
    )
with hdx_col2:
    hdx_exp = st.file_uploader(
        "Experimental uptake",
        type=["txt", "dat", "csv"],
        disabled=not use_hdx,
        help="Lines: uptake sigma — or pep_idx time uptake sigma for kinetics.",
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
    if use_saxs and not _saxs_backend_available():
        st.error(
            "No SAXS backend available. Install pyausaxs "
            "(`pip install pyausaxs`), or put FoXS / Pepsi-SAXS on PATH."
        )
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
            saxs_backend=saxs_backend_key,
            saxs_options=saxs_options if use_saxs else None,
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
                if use_saxs and saxs_backend_key:
                    st.write(
                        "SAXS calculator:",
                        next(
                            label
                            for key, label in saxs_backends
                            if key == saxs_backend_key
                        ),
                    )
                st.write("Extracting PDBs and computing observables…")
                result = run_full_pipeline(pdb_uploads, config)
                status.update(label="Done", state="complete")
            except Exception as exc:
                status.update(label="Failed", state="error")
                st.exception(exc)
                st.stop()

        backend_note = work / "saxs" / "saxs_backend.txt"
        if use_saxs and backend_note.exists():
            st.caption("SAXS backend used: {}".format(backend_note.read_text().strip()))

        m1, m2, m3, m4 = st.columns(4)
        if result.saxs_chi2 is not None:
            m1.metric(
                "SAXS χ²",
                f"{result.saxs_chi2:.3f}",
                help=RESULT_TOOLTIPS["metric_saxs_chi2"],
            )
        if result.jsd is not None:
            m2.metric(
                "JSD",
                f"{result.jsd:.4f}",
                help=RESULT_TOOLTIPS["metric_jsd"],
            )
        if result.hdx_rmse is not None:
            m3.metric(
                "HDX RMSE",
                f"{result.hdx_rmse:.4f}",
                help=RESULT_TOOLTIPS["metric_hdx_rmse"],
            )
        if result.xl_mean_psat is not None:
            m4.metric(
                "Mean XL p(sat)",
                f"{result.xl_mean_psat:.3f}",
                help=RESULT_TOOLTIPS["metric_xl_psat"],
            )

        _heading("Posterior mean weights", "weights_bar")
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

        hdx_plot_keys = [
            k
            for k in result.plots
            if k.startswith("hdx_") and str(result.plots[k]).endswith(".png")
        ]
        if hdx_plot_keys:
            st.markdown("### HDX-MS diagnostics")
            for key in sorted(hdx_plot_keys):
                title = _HDX_PLOT_TITLES.get(
                    key, key.replace("hdx_", "").replace("_", " ").title()
                )
                _heading(title, key)
                st.image(str(result.plots[key]))

        if "saxs_fit" in result.plots:
            _heading("SAXS fit", "saxs_fit")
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
                title = _STAN_PLOT_TITLES.get(key, key.replace("_", " ").title())
                _heading(title, key if key in RESULT_TOOLTIPS else None, RESULT_TOOLTIPS.get(key))
                st.image(str(path))

        if "xl_psat" in result.tables:
            _heading("XL satisfaction probability (posterior mean)", "xl_psat")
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
