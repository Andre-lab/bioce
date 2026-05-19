"""Pipeline tests (HDX+XL from PDB; SAXS if FoXS/Pepsi available)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

FIXTURES = Path(__file__).parent / "fixtures"


class _FakeUpload:
    def __init__(self, path: Path):
        self.name = path.name
        self._path = path

    def getvalue(self):
        return self._path.read_bytes()


@pytest.fixture
def mini_pdbs():
    return [
        _FakeUpload(FIXTURES / "two_chain_mini_A.pdb"),
        _FakeUpload(FIXTURES / "two_chain_mini_B.pdb"),
    ]


def test_observables_xl_hdx(mini_pdbs, tmp_path):
    pytest.importorskip("Bio.PDB")
    from structure_observables import (
        extract_pdbs,
        generate_hdx_matrix,
        generate_xl_distance_matrix,
        parse_hdx_peptides,
        parse_xl_restraints,
    )

    pdb_dir = tmp_path / "pdbs"
    paths = extract_pdbs(mini_pdbs, pdb_dir)
    xl_lines = ["2 25 1 30 3", "10 15 0 30 3"]
    records = parse_xl_restraints(xl_lines)
    _, sim_xl, dist = generate_xl_distance_matrix(paths, records, tmp_path / "xl")
    assert dist.shape == (2, 2)
    assert dist[0, 0] < dist[0, 1]

    peptides = parse_hdx_peptides(["A 2 10", "A 15 25"])
    _, sim_h = generate_hdx_matrix(paths, peptides, tmp_path / "hdx")
    assert sim_h.shape == (2, 2)


def test_pipeline_hdx_xl_inference(mini_pdbs, tmp_path):
    pytest.importorskip("stan")
    pytest.importorskip("Bio.PDB")
    from bioce_pipeline import PipelineConfig, run_full_pipeline

    config = PipelineConfig(
        work_dir=tmp_path / "run",
        use_saxs=False,
        use_hdx=True,
        use_xl=True,
        iterations=60,
        chains=2,
        njobs=2,
        hdx_peptide_lines=["A 2 10", "A 15 25"],
        hdx_exp_lines=["0.3 0.05", "0.55 0.05"],
        xl_restraint_lines=["2 25 1", "10 15 0"],
    )
    result = run_full_pipeline(mini_pdbs, config)
    assert result.bayesian_weights.shape[0] == 2
    assert np.isclose(result.bayesian_weights.sum(), 1.0, atol=0.02)
