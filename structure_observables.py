"""
Compute SAXS, HDX, and XL-MS observables from PDB conformers.

SAXS: FoXS (preferred) or Pepsi-SAXS if available on PATH.
HDX: peptide mean relative SASA (Shrake–Rupley) as a protection proxy.
XL: Cα–Cα distances for residue pairs in the restraint list.
"""
from __future__ import annotations

import os
import shlex
import shutil
import zipfile
from pathlib import Path
from subprocess import PIPE, Popen
from typing import List, Optional, Sequence, Tuple

import numpy as np

try:
    from Bio.PDB import PDBParser, ShrakeRupley
    from Bio.PDB.Polypeptide import is_aa
    _HAS_BIOPYTHON = True
except ImportError:
    _HAS_BIOPYTHON = False

PDBParser_instance = PDBParser(QUIET=True) if _HAS_BIOPYTHON else None


def _foxs_on_path() -> bool:
    return shutil.which("foxs") is not None


def _pepsi_on_path() -> bool:
    return shutil.which("Pepsi-SAXS") is not None


def extract_pdbs(uploaded, dest_dir: Path) -> List[Path]:
    """Save uploaded Streamlit files or a zip archive into dest_dir; return .pdb paths."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    paths: List[Path] = []
    for item in uploaded:
        name = getattr(item, "name", str(item))
        if name.lower().endswith(".zip"):
            with zipfile.ZipFile(item) as zf:
                zf.extractall(dest_dir)
        else:
            data = item.getvalue() if hasattr(item, "getvalue") else Path(item).read_bytes()
            out = dest_dir / Path(name).name
            out.write_bytes(data)
    for pdb in sorted(dest_dir.rglob("*.pdb")):
        paths.append(pdb)
    for pdb in sorted(dest_dir.rglob("*.PDB")):
        if pdb not in paths:
            paths.append(pdb)
    if not paths:
        raise ValueError("No PDB files found in upload.")
    return paths


def _run_foxs(pdb_path: Path, exp_path: Path, work_dir: Path) -> List[float]:
    cmd = "foxs {} {}".format(pdb_path, exp_path)
    proc = Popen(shlex.split(cmd), stdout=PIPE, cwd=str(work_dir), shell=False)
    proc.wait()
    out_name = pdb_path.stem + "_" + exp_path.name
    foxs_file = work_dir / out_name
    if not foxs_file.exists():
        foxs_file = pdb_path.parent / out_name
    if not foxs_file.exists():
        raise RuntimeError("FoXS did not produce {}".format(out_name))
    lines = foxs_file.read_text().splitlines()[1:]
    norm_c = 1e8
    scaling_c = norm_c * float(lines[0].split(",")[1][12:])
    intensities = []
    for line in lines[2:]:
        intensities.append(float(line.split()[2]) / scaling_c)
    return intensities


def _pepsi_output_stem(pdb_path: Path, exp_path: Path) -> str:
    return "{}-{}".format(pdb_path.stem, exp_path.stem)


def _find_pepsi_output(pdb_path: Path, exp_path: Path, *search_dirs: Path) -> Tuple[Path, Path]:
    """Pepsi-SAXS writes ``{pdb_stem}-{exp_stem}.fit`` (and .log) to the process cwd."""
    stem = _pepsi_output_stem(pdb_path, exp_path)
    fit_name = stem + ".fit"
    log_name = stem + ".log"
    seen = []
    for directory in search_dirs:
        if directory is None:
            continue
        directory = Path(directory)
        key = str(directory.resolve())
        if key in seen:
            continue
        seen.append(key)
        fit_file = directory / fit_name
        log_file = directory / log_name
        if fit_file.exists() and log_file.exists():
            return fit_file, log_file
    raise FileNotFoundError(
        "Pepsi-SAXS output not found (looked for {} and {} in {}). "
        "Ensure Pepsi-SAXS completed successfully.".format(
            fit_name, log_name, ", ".join(seen) or "no directories"
        )
    )


def _run_pepsi(pdb_path: Path, exp_path: Path, work_cwd: Optional[Path] = None) -> np.ndarray:
    work_cwd = Path(work_cwd) if work_cwd is not None else exp_path.parent
    work_cwd.mkdir(parents=True, exist_ok=True)
    cmd = (
        "Pepsi-SAXS --dp_min 0 --dp_max 0 --dp_N 1 --r0_min_factor 1 "
        "--r0_max_factor 1 --r0_N 1 {} {}".format(pdb_path, exp_path)
    )
    proc = Popen(
        shlex.split(cmd),
        stdout=PIPE,
        stderr=PIPE,
        cwd=str(work_cwd),
        shell=False,
    )
    stdout, stderr = proc.communicate()
    if proc.returncode != 0:
        err = (stderr or stdout or b"").decode(errors="replace").strip()
        raise RuntimeError(
            "Pepsi-SAXS failed (exit {}): {}".format(proc.returncode, err or cmd)
        )
    fit_file, log_path = _find_pepsi_output(
        pdb_path,
        exp_path,
        work_cwd,
        exp_path.parent,
        pdb_path.parent,
        Path.cwd(),
    )
    data = np.genfromtxt(fit_file, skip_header=6)
    intensity = data[:, 3]
    log_lines = log_path.read_text().splitlines()
    scaling_line = None
    for line in log_lines:
        if "Scaling factor" in line:
            scaling_line = line
            break
    if scaling_line is None:
        raise RuntimeError("Pepsi-SAXS scaling factor not found in {}".format(log_path))
    scale = float(scaling_line.split(":")[-1])
    return intensity / scale


def generate_saxs_matrix(
    pdb_paths: Sequence[Path],
    experimental_path: Path,
    out_dir: Path,
) -> Tuple[Path, Path, Path, np.ndarray]:
    """
    Write SimulatedIntensities.txt, weights.txt, structures.txt; return paths + matrix.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    exp_copy = out_dir / experimental_path.name
    shutil.copy(experimental_path, exp_copy)

    if _foxs_on_path():
        backend = "FoXS"
        columns = []
        for pdb in pdb_paths:
            columns.append(_run_foxs(pdb, exp_copy, pdb.parent))
    elif _pepsi_on_path():
        backend = "Pepsi-SAXS"
        columns = [_run_pepsi(pdb, exp_copy, work_cwd=out_dir) for pdb in pdb_paths]
    else:
        raise RuntimeError(
            "Neither FoXS nor Pepsi-SAXS found on PATH. "
            "Install ATSAS FoXS or Pepsi-SAXS for SAXS simulation."
        )

    sim = np.column_stack(columns)
    names = [p.stem for p in pdb_paths]
    n = len(names)
    priors = np.full(n, 1.0 / n)

    sim_path = out_dir / "SimulatedIntensities.txt"
    weights_path = out_dir / "weights.txt"
    names_path = out_dir / "structures.txt"
    np.savetxt(sim_path, sim, fmt="%.8g")
    np.savetxt(weights_path, priors, fmt="%.8g")
    with open(names_path, "w") as handle:
        handle.write(" ".join(names) + "\n")

    (out_dir / "saxs_backend.txt").write_text(backend)
    return sim_path, weights_path, names_path, sim


def _get_ca_coord(structure, chain_id: str, resseq: int):
    model = structure[0]
    chain = model[chain_id] if chain_id in [c.id for c in model] else model.child_list[0]
    res = chain[resseq]
    for atom_name in ("CA", "CB", "N"):
        if atom_name in res:
            return res[atom_name].coord
    raise KeyError("No CA/CB/N for {}:{}".format(chain_id, resseq))


def ca_distance(pdb_path: Path, chain_i: str, res_i: int, chain_j: str, res_j: int) -> float:
    if not _HAS_BIOPYTHON:
        raise RuntimeError("BioPython is required for XL/HDX from PDB (pip install biopython).")
    structure = PDBParser_instance.get_structure("bioce", str(pdb_path))
    ci = _get_ca_coord(structure, chain_i, res_i)
    cj = _get_ca_coord(structure, chain_j, res_j)
    return float(np.linalg.norm(ci - cj))


def parse_xl_restraints(lines: List[str]) -> List[dict]:
    """
  Parse crosslink lines. Supported formats per line:
    res_i res_j z [d_max] [tau]
    chain_i res_i chain_j res_j z [d_max] [tau]
    """
    records = []
    for raw in lines:
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        if len(parts) in (3, 4, 5):
            res_i, res_j, z = int(parts[0]), int(parts[1]), int(float(parts[2]))
            d_max = float(parts[3]) if len(parts) > 3 else 30.0
            tau = float(parts[4]) if len(parts) > 4 else 3.0
            records.append({
                "chain_i": "A", "res_i": res_i, "chain_j": "A", "res_j": res_j,
                "z": z, "d_max": d_max, "tau": tau,
            })
        else:
            chain_i, res_i = parts[0], int(parts[1])
            chain_j, res_j = parts[2], int(parts[3])
            z = int(float(parts[4]))
            d_max = float(parts[5]) if len(parts) > 5 else 30.0
            tau = float(parts[6]) if len(parts) > 6 else 3.0
            records.append({
                "chain_i": chain_i, "res_i": res_i, "chain_j": chain_j, "res_j": res_j,
                "z": z, "d_max": d_max, "tau": tau,
            })
    if not records:
        raise ValueError("No XL restraints parsed.")
    return records


def write_xl_restraints_std(records: List[dict], path: Path) -> None:
    with open(path, "w") as handle:
        for r in records:
            handle.write(
                "{} {} {} {} {} {} {}\n".format(
                    r["chain_i"], r["res_i"], r["chain_j"], r["res_j"],
                    r["z"], r["d_max"], r["tau"],
                )
            )


def generate_xl_distance_matrix(
    pdb_paths: Sequence[Path],
    records: List[dict],
    out_dir: Path,
) -> Tuple[Path, Path, np.ndarray]:
    out_dir.mkdir(parents=True, exist_ok=True)
    n_xl = len(records)
    n_struct = len(pdb_paths)
    dist = np.zeros((n_xl, n_struct))
    for j, pdb in enumerate(pdb_paths):
        for i, rec in enumerate(records):
            try:
                dist[i, j] = ca_distance(
                    pdb, rec["chain_i"], rec["res_i"], rec["chain_j"], rec["res_j"]
                )
            except (KeyError, IndexError) as exc:
                dist[i, j] = 999.0
    xl_path = out_dir / "xl_restraints.dat"
    write_xl_restraints_for_stan(records, xl_path)
    write_xl_restraints_std(records, out_dir / "xl_restraints_full.dat")
    sim_path = out_dir / "SimulatedXLdistances.txt"
    np.savetxt(sim_path, dist, fmt="%.4f")
    return xl_path, sim_path, dist


def parse_hdx_peptides(lines: List[str]) -> List[dict]:
    """Each line: chain start_res end_res (1-based inclusive)."""
    peptides = []
    for raw in lines:
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        peptides.append({
            "chain": parts[0],
            "start": int(parts[1]),
            "end": int(parts[2]),
        })
    if not peptides:
        raise ValueError("No HDX peptides defined.")
    return peptides


def parse_hdx_experimental(
    lines: List[str], n_peptides: int
) -> Tuple[np.ndarray, np.ndarray, Optional[np.ndarray]]:
    """
    Formats:
      uptake sigma  (n_peptides lines, single time point)
      uptake sigma  (n_peptides * n_times lines, flattened time series;
                     peptide-major, time-minor — same order as SimulatedHDX.txt)
      pep_idx time uptake sigma  (multiple time points; pep_idx 0-based)
    Returns (uptake, sigma, pep_indices) where pep_indices is None for single-time.
    """
    rows = []
    for raw in lines:
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        rows.append([float(x) for x in line.split()])
    if not rows:
        raise ValueError("No HDX experimental data.")
    arr = np.asarray(rows)
    if arr.shape[1] == 2:
        n_obs = arr.shape[0]
        if n_obs == n_peptides:
            return arr[:, 0], arr[:, 1], None
        if n_obs > n_peptides and n_obs % n_peptides == 0:
            n_times = n_obs // n_peptides
            pep_indices = np.repeat(np.arange(n_peptides), n_times)
            return arr[:, 0], arr[:, 1], pep_indices
        raise ValueError(
            "Expected {} peptide uptake rows (or {} × n_times flattened), got {}".format(
                n_peptides, n_peptides, n_obs
            )
        )
    if arr.shape[1] >= 4:
        order = np.lexsort((arr[:, 1], arr[:, 0]))
        arr = arr[order]
        pep_idx = arr[:, 0].astype(int)
        return arr[:, 2], arr[:, 3], pep_idx
    raise ValueError("HDX experimental file: use 'uptake sigma' or 'pep_idx time uptake sigma'.")


def peptide_mean_relative_sasa(pdb_path: Path, chain_id: str, start: int, end: int) -> float:
    if not _HAS_BIOPYTHON:
        raise RuntimeError("BioPython is required for HDX from PDB.")
    structure = PDBParser_instance.get_structure("bioce", str(pdb_path))
    sr = ShrakeRupley()
    sr.compute(structure, level="R")
    model = structure[0]
    chain = model[chain_id] if chain_id in [c.id for c in model] else model.child_list[0]
    values = []
    for res in chain:
        if not is_aa(res, standard=True):
            continue
        if res.id[1] < start or res.id[1] > end:
            continue
        sasa = res.sasa if hasattr(res, "sasa") else 0.0
        values.append(sasa)
    if not values:
        return 0.5
    mean_sasa = float(np.mean(values))
    return min(1.0, mean_sasa / 200.0)


def generate_hdx_matrix(
    pdb_paths: Sequence[Path],
    peptides: List[dict],
    out_dir: Path,
    pep_indices: Optional[np.ndarray] = None,
) -> Tuple[Path, np.ndarray]:
    """Build simulated HDX matrix; rows follow pep_indices or one row per peptide."""
    out_dir.mkdir(parents=True, exist_ok=True)
    if pep_indices is None:
        obs_pep = list(range(len(peptides)))
    else:
        obs_pep = [int(i) for i in pep_indices]
    n_obs = len(obs_pep)
    n_struct = len(pdb_paths)
    sim = np.zeros((n_obs, n_struct))
    cache = {}
    for j, pdb in enumerate(pdb_paths):
        for row_i, pidx in enumerate(obs_pep):
            key = (pidx, j)
            if key not in cache:
                pep = peptides[pidx]
                cache[key] = peptide_mean_relative_sasa(
                    pdb, pep["chain"], pep["start"], pep["end"]
                )
            sim[row_i, j] = cache[key]
    sim_path = out_dir / "SimulatedHDX.txt"
    np.savetxt(sim_path, sim, fmt="%.6f")
    return sim_path, sim


def write_xl_restraints_for_stan(records: List[dict], path: Path) -> None:
    """Stan reader format: res_i res_j z [d_max] [tau]."""
    with open(path, "w") as handle:
        for r in records:
            handle.write(
                "{} {} {} {} {}\n".format(
                    r["res_i"], r["res_j"], r["z"], r["d_max"], r["tau"]
                )
            )


def write_hdx_experimental(uptake: np.ndarray, sigma: np.ndarray, path: Path) -> None:
    np.savetxt(path, np.column_stack([uptake, sigma]), fmt="%.6f")
