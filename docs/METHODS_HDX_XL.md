# Materials and Methods: HDX-MS and XL-MS extensions in bioce

This section describes the hydrogen–deuterium exchange mass spectrometry (HDX-MS) and cross-linking mass spectrometry (XL-MS) likelihoods added to the bioce Bayesian ensemble framework. Small-angle X-ray scattering (SAXS) inference in bioce is described in Potrzebowski et al. (PLOS Computational Biology, 2018); here we assume the same conformational library and population-weight formalism, and document only the new modalities and their integration.

**Workflow diagram:** [WORKFLOW.md](WORKFLOW.md)

---

## Overview

We extend bioce to combine HDX-MS and XL-MS data with a shared discrete ensemble of *K* structural conformers {*S*₁,…,*S*ₖ}. Each conformer has a non-negative population weight *w*ₖ with Σₖ *w*ₖ = 1. Experimental observables are predicted as ensemble averages over conformers, and independent likelihoods for each modality are multiplied in a joint Stan model (`fullBayesianMultimodal.py`, `stan_models.py`). When SAXS is included in the same run, it shares the same weight vector; the SAXS scale factor applies only to the scattering term and is not part of the HDX or XL blocks.

---

## Structural library and per-conformer observables

The input structural library is the same as in the original bioce workflow: one three-dimensional model per ensemble member (PDB format). For each modality we precompute a matrix of predicted observables with rows indexed by experimental observations (HDX peptides or time points; XL restraints) and columns indexed by conformers.

### HDX-MS predicted uptake

For each peptide *i*, defined by chain identifier, and inclusive residue range [*start*ᵢ, *end*ᵢ], we compute a structure-based solvent-exposure proxy from conformer *S*ₖ. Residue solvent-accessible surface area (SASA) is calculated with the Shrake–Rupley algorithm (BioPython `ShrakeRupley`, residue-level). The mean SASA over standard amino-acid residues in the peptide range is divided by 200 Å² and capped at 1:

$$D_{\mathrm{pred},i}(S_k) = \min\!\left(1,\; \frac{1}{|P_i|}\sum_{r \in P_i} \frac{\mathrm{SASA}_r(S_k)}{200}\right)$$

where *P*ᵢ is the set of residues in peptide *i* and |*P*ᵢ| is the number of residues contributing. Higher values correspond to greater apparent solvent exposure (a simple proxy for deuterium uptake). This implementation does not fit exchange kinetics (e.g. logistic or Weibull curves); users may supply externally computed per-conformer uptake matrices via `prepareHDX.py` instead of the built-in SASA proxy (`structure_observables.py`).

### XL-MS predicted distances

For each crosslink restraint *l* between residues (*chain*ᵢ, *res*ᵢ) and (*chain*ⱼ, *res*ⱼ), we compute the Euclidean distance between preferred backbone atoms in conformer *S*ₖ, using Cα when present, otherwise Cβ or N. The distance *d*ₗ(*S*ₖ) is stored in Å. If atoms or residues are missing, a penalty distance of 999 Å is assigned so the restraint is effectively unsatisfied in that conformer.

---

## HDX-MS likelihood

Experimental HDX data are reduced to peptide-level deuterium uptake values *y*ᵢ with associated uncertainties *σ*ᵢ. Observations may represent a single time point per peptide (one row per peptide) or multiple time points encoded as flattened rows with peptide index and time (`multimodal_io.py`).

The ensemble-averaged predicted uptake is

$$\hat{D}_i = \sum_{k=1}^{K} w_k\, D_{\mathrm{pred},i}(S_k).$$

Each observation is modeled with a Gaussian likelihood:

$$y_i \sim \mathcal{N}(\hat{D}_i,\, \sigma_i^2).$$

In Stan (`stan_code_HDX`, and jointly in `stan_code_SAXS_HDX`, `stan_code_HDX_XL`, `stan_code_SAXS_HDX_XL`), the predicted vector is formed as **sim_hdx** × **w**, where **sim_hdx** is the *n*ₒᵦₛ × *K* matrix of *D*ₚᵣₑ𝒹,ᵢ(*S*ₖ).

---

## XL-MS likelihood

Crosslinks are treated as probabilistic distance restraints rather than hard cutoffs. For restraint *l*, let *z*ₗ ∈ {0,1} indicate whether the crosslink was reported (*z*ₗ = 1) or listed as absent/decoy (*z*ₗ = 0). User-specified or default parameters are the effective maximum linker distance *d*ₘₐₓ,ₗ (default 30 Å) and softness *τ*ₗ (default 3 Å), which absorb linker length, flexibility, and assignment uncertainty.

Per conformer, a soft satisfaction score is

$$s_{l,k} = \mathrm{logit}^{-1}\!\left(\frac{d_{\max,l} - d_l(S_k)}{\tau_l}\right) = \frac{1}{1 + \exp\!\left(\frac{d_l(S_k) - d_{\max,l}}{\tau_l}\right)}.$$

The ensemble probability that the restraint is satisfied is

$$p_{\mathrm{sat},l} = \sum_{k=1}^{K} w_k\, s_{l,k}.$$

Observed crosslinks are modeled with a Bernoulli likelihood:

$$z_l \sim \mathrm{Bernoulli}(p_{\mathrm{sat},l}).$$

An optional false-positive mixture (`stan_code_XL_FP`, CLI flag `--xl-fp-mixture`) introduces a global false-positive rate *π*ₑₚ with prior *π*ₑₚ ~ Beta(1, 9):

$$P(z_l = 1) = (1 - \pi_{\mathrm{fp}})\, p_{\mathrm{sat},l} + \pi_{\mathrm{fp}}\, (1 - p_{\mathrm{sat},l}).$$

**Non-observed crosslinks** (links not reported in the restraint list) are not scored as negatives, avoiding penalty for conformers when detectability, digestion, or sampling limits crosslink identification.

Posterior satisfaction probabilities *p*ₛₐₜ,ₗ are computed in generated quantities (`xl_posterior_predict`) for each MCMC draw and summarized (e.g. posterior mean per restraint).

---

## Priors and Bayesian inference

Population weights are constrained to the simplex with a Dirichlet prior,

$$\mathbf{w} \sim \mathrm{Dirichlet}(\boldsymbol{\alpha}),$$

where **α** is read from a user file (e.g. uniform αₖ = 1, or energy-informed priors when combined with the SAXS+energy models in the original bioce release). HDX and XL modules use the same **w** as SAXS when run jointly.

Inference uses Hamiltonian Monte Carlo with the No-U-Turn Sampler (NUTS) via PyStan 3 (`stan_run.build_and_sample`). Total iterations per chain are split equally into warmup and sampling (PyStan 2–compatible default: half warmup, half samples). Typical CLI defaults are 2000 iterations and 4 chains (`fullBayesianMultimodal.py`); the Streamlit app uses lower defaults for interactive use.

Software: Python 3, NumPy, Stan/PyStan 3 (httpstan backend), BioPython for PDB parsing and SASA when using the automated pipeline (`bioce_pipeline.py`, `app.py`).

---

## Data preparation and software

**Command-line workflow**

| Step | Script | Output |
|------|--------|--------|
| HDX simulated matrix (SASA proxy or external) | `structure_observables.py` / `prepareHDX.py` | `SimulatedHDX.txt` (rows = observations, columns = conformers) |
| HDX simulated matrix (HDXer kinetics) | `runHDXerEnsemble.py`, `convertHDXer.py` | `SimulatedHDX.txt` from [HDXer](https://github.com/Lucy-Forrest-Lab/HDXer) `calc_hdx` outputs |
| XL distance matrix | `prepareXLMS.py` | `SimulatedXLdistances.txt` |
| Inference | `fullBayesianMultimodal.py` | Posterior samples, weight plots |

**Experimental file formats**

- `hdx_exp.dat`: columns `uptake` `sigma`, or `peptide_index` `time` `uptake` `sigma` for time series.
- `hdx_peptides.txt` (pipeline/app): `chain` `start` `end` per line.
- `xl_restraints.dat`: `res_i` `res_j` `z` [`d_max`] [`tau`], or `chain_i` `res_i` `chain_j` `res_j` `z` [`d_max`] [`tau`].

**Web interface**

The Streamlit application (`app.py`) runs the same Stan models: users upload PDB conformers and experimental files; the app builds simulated matrices (SASA-based HDX proxy, Cα distances for XL) and calls `bioce_pipeline.run_full_pipeline`.

---

## Post hoc validation

- **HDX:** root-mean-square error between observed uptake and posterior mean ensemble prediction *D̂* (`bioce_pipeline.py`).
- **XL:** posterior mean of *p*ₛₐₜ,ₗ per restraint from generated quantities.

These metrics are diagnostic summaries; formal model comparison (e.g. Bayes factors, LOO) follows the original bioce SAXS workflow where implemented.

---

## Limitations

1. **HDX:** The default structure-to-uptake mapping uses mean peptide SASA, not hydrogen-exchange kinetics, LC-MS peak integration, or condition-specific Weibull/logistic models (cf. Crook et al., J. Proteome Res. 2023). For kinetic predictions, use `runHDXerEnsemble.py` with [HDXer](https://github.com/Lucy-Forrest-Lab/HDXer) or supply precomputed `SimulatedHDX.txt` via `prepareHDX.py`.
2. **XL:** Distances use Cα (or fallback) pairs, not full linker chemistry or atom-specific crosslinker geometry. There is no explicit model for undetected crosslinks beyond omitting them from the restraint list.
3. **Ensemble selection:** Variational Bayesian model selection (`variationalBayesian.py`) has not been extended to multimodal HDX/XL likelihoods; users may pre-filter conformers with SAXS-only VB before multimodal inference.

---

## Key references

1. Potrzebowski W., Trewhella J., Andre I. Bayesian inference of protein conformational ensembles from limited structural data. *PLOS Computational Biology* **14**, e1006641 (2018).
2. Crook O. M., Gittens N., Chung C.-w., Deane C. M. A Functional Bayesian Model for Hydrogen-Deuterium Exchange Mass Spectrometry. *Journal of Proteome Research* **22**, 2959–2972 (2023). *(Related methodology; kinetic HDX layer not implemented in bioce.)*
3. Stan Development Team. Stan modeling language users guide and reference manual (versions cited with PyStan 3 install).
4. BioPython project: PDB parsing and Shrake–Rupley SASA (Cock et al., *Bioinformatics* 2009).

---

*Document version: bioce multimodal extension (HDX/XL). Implementation: `stan_models.py`, `structure_observables.py`, `fullBayesianMultimodal.py`, `multimodal_io.py`.*
