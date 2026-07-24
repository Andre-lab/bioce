# Bioce multimodal workflow

End-to-end flow for Bayesian ensemble inference with SAXS, HDX-MS, and/or XL-MS. The same logic runs via **CLI** (`fullBayesianMultimodal.py`) or the **Streamlit app** (`app.py` → `bioce_pipeline.py`).

See also: [METHODS_HDX_XL.md](METHODS_HDX_XL.md) for equations, [HDX_PXD033698_nsp7-11.md](HDX_PXD033698_nsp7-11.md) for PRIDE HDX mapping, [XL_PXD033748.md](XL_PXD033748.md) for PRIDE XL mapping, and [README.md](../README.md) for usage commands.

---

## Overview

```mermaid
flowchart TB
  subgraph inputs [User inputs]
    PDB["PDB ensemble\n(zip or files)"]
    SAXSexp["SAXS curve\nq, I, sigma"]
    HDXpep["HDX peptides\nchain start end"]
    HDXexp["HDX uptake\nuptake sigma"]
    XLrest["XL restraints\nres_i res_j z"]
  end

  subgraph prep [Per-conformer observables]
    FoXS["pyausaxs / FoXS / Pepsi-SAXS"]
    SASA["Peptide SASA\nShrake-Rupley"]
    CAdist["C-alpha distances"]
    SimSAXS["SimulatedIntensities.txt"]
    SimHDX["SimulatedHDX.txt"]
    SimXL["SimulatedXLdistances.txt"]
  end

  subgraph stan [Stan NUTS inference]
    W["Population weights w\nDirichlet prior"]
    LikSAXS["SAXS: Normal likelihood"]
    LikHDX["HDX: Normal likelihood"]
    LikXL["XL: Bernoulli likelihood"]
    Joint["Joint posterior\nshared w"]
  end

  subgraph outputs [Outputs]
    Weights["Posterior mean weights"]
    Chi2["SAXS chi-squared"]
    RMSE["HDX RMSE"]
    Psat["XL p_sat per link"]
    Plots["Fit plots and CSV"]
  end

  PDB --> FoXS
  PDB --> SASA
  PDB --> CAdist
  SAXSexp --> FoXS
  FoXS --> SimSAXS
  HDXpep --> SASA
  HDXexp --> SimHDX
  SASA --> SimHDX
  XLrest --> CAdist
  CAdist --> SimXL

  SimSAXS --> LikSAXS
  SimHDX --> LikHDX
  SimXL --> LikXL
  SAXSexp --> LikSAXS
  HDXexp --> LikHDX
  XLrest --> LikXL

  W --> LikSAXS
  W --> LikHDX
  W --> LikXL
  LikSAXS --> Joint
  LikHDX --> Joint
  LikXL --> Joint

  Joint --> Weights
  Joint --> Chi2
  Joint --> RMSE
  Joint --> Psat
  Joint --> Plots
```

---

## Modality selection

Any non-empty subset of SAXS, HDX, and XL is supported. Stan model choice is automatic:

```mermaid
flowchart LR
  subgraph mods [Enabled modalities]
    S[SAXS]
    H[HDX]
    X[XL]
  end

  S --> M1[stan_code]
  H --> M2[stan_code_HDX]
  X --> M3[stan_code_XL]

  S --> SH[stan_code_SAXS_HDX]
  H --> SH
  S --> SX[stan_code_SAXS_XL]
  X --> SX
  H --> HX[stan_code_HDX_XL]
  X --> HX
  S --> SHX[stan_code_SAXS_HDX_XL]
  H --> SHX
  X --> SHX
```

| SAXS | HDX | XL | Script / model |
|:----:|:---:|:--:|----------------|
| | ✓ | | `stan_code_HDX` |
| | | ✓ | `stan_code_XL` |
| ✓ | | | `stan_code` (SAXS-only) |
| ✓ | ✓ | | `stan_code_SAXS_HDX` |
| ✓ | | ✓ | `stan_code_SAXS_XL` |
| | ✓ | ✓ | `stan_code_HDX_XL` |
| ✓ | ✓ | ✓ | `stan_code_SAXS_HDX_XL` |

---

## CLI vs web app

```mermaid
flowchart TB
  subgraph cli [Command line]
    P1[prepareBayesian.py / prepareHDX.py / prepareXLMS.py]
    P2[fullBayesianMultimodal.py]
    P1 --> P2
  end

  subgraph web [Streamlit app.py]
    U[Upload PDBs and data files]
    BP[bioce_pipeline.run_full_pipeline]
    U --> BP
  end

  subgraph core [Shared core]
    SO[structure_observables.py]
    SM[stan_models.py]
    SR[stan_run.build_and_sample]
    SO --> SM --> SR
  end

  P2 --> core
  BP --> SO
  BP --> SM
```

---

## HDX and XL at a glance

```mermaid
flowchart LR
  subgraph hdx [HDX-MS]
    Dpred["D_pred,i(S_k)\nmean peptide SASA / 200"]
    Dhat["D_hat_i = sum w_k D_pred"]
    Y["y_i ~ Normal(D_hat, sigma)"]
    Dpred --> Dhat --> Y
  end

  subgraph xl [XL-MS]
    dlk["d_l(S_k)\nCA distance"]
    sat["s_l,k = sigmoid((d_max - d)/tau)"]
    psat["p_sat = sum w_k s_l,k"]
    Z["z_l ~ Bernoulli(p_sat)"]
    dlk --> sat --> psat --> Z
  end

  w["weights w"] --> Dhat
  w --> psat
```

---

*Render these diagrams in GitHub, VS Code (Mermaid extension), or [mermaid.live](https://mermaid.live).*
