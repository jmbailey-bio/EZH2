#!/usr/bin/env python3
"""16-Structure Atomic-Resolution 3D Structural Atlas of Human PRC2 (EZH2
UniProt Q15910-1 [746 aa] / NM_004456.5 [751 aa], EED UniProt O75530 [441 aa],
SUZ12 UniProt Q15022) Spanning Three Distinct Druggable Pockets:
  1. Catalytic EZH2 SET/SAL SAM-Competitive Pocket (5LS6, 5WG6 GSK126, 5IJ7 WT,
     5IJ8 Y641N, 4W2R, 5HYN SAH/Y641N, 4MI5 apo SET).
  2. 2026 Quaternary Allosteric SAL-SRM-I-SET-EED Interface (9KOH, 9KOG C36).
  3. Allosteric EED WD40 H3K27me3-Reading Pocket Bypassing Catalytic Resistance
     (7QK4 MAK683, 5GSA EED226, 5WUK EED[G255D]+EED226, 5K0M A-395, 7MSB
     EEDi-4259, 6W7G EEDi-1056, 7P3C Compound 4).

Methodological Rigor:
  - Direct sequence alignment of every polymer chain to canonical UniProt
    Q15910-1 (746 aa) and O75530 (441 aa) via gemmi.align_string_sequences
    (zero hardcoded flat residue-number offsets; dual 746-aa / 751-aa reporting).
  - Strict exclusion of ALL zero-occupancy (occupancy <= 0.0) atoms from BOTH
    target atoms (ligands, lysine side chains/NZ) AND occluding environments,
    with deterministic single-conformer altloc selection.
  - Exact 160-point Fibonacci Shrake-Rupley SASA (1.40 A probe, Bondi vdW radii)
    on Biological Assembly 1 vs. full crystallographic lattice built via gemmi
    dynamic fractional-coordinate bounding boxes (14.0 A pad across all space-group
    symmetry operations; explicitly disabled for cryo-EM P 1 particles).
  - Direct ligand heavy-atom & canonical SMILES cross-check against RCSB CCD JSON.
  - Surface lysine ubiquitination atlas (strictly observed NZ occupancy > 0.0,
    side-chain SASA >= 40 A^2, 10-25 A optimal window and <= 30 A reach).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import pandas as pd
import requests

BASE_DIR = Path(__file__).resolve().parent
PDB_DIR = BASE_DIR / ".cache" / "pdb"
DEPMAP_DIR = BASE_DIR / ".cache" / "depmap"
PDB_DIR.mkdir(parents=True, exist_ok=True)

PDB_ATLAS: list[dict[str, Any]] = [
    # Group A: Catalytic EZH2 SET/SAL SAM-Competitive Pocket & Reference Assemblies
    {"pdb": "5LS6", "pocket": "EZH2_Catalytic_SET_SAL", "lig": "74D", "lig_name": "Pyridone Inhibitor 1 (CPI-1205 class)", "pmid": "27739677", "method": "X-ray", "species_note": "Human PRC2"},
    {"pdb": "5WG6", "pocket": "EZH2_Catalytic_SET_SAL", "lig": "A9G", "lig_name": "GSK126 (Clinical SAM-competitive)", "pmid": "29904056", "method": "X-ray", "species_note": "Human PRC2"},
    {"pdb": "5IJ7", "pocket": "EZH2_Catalytic_SET_SAL", "lig": "6BN", "lig_name": "Pyridone Inhibitor (WT Hs/Ac PRC2)", "pmid": "27122193", "method": "X-ray", "species_note": "Hs/Ac chimera EZH2 + Hs EED/SUZ12"},
    {"pdb": "5IJ8", "pocket": "EZH2_Catalytic_SET_SAL", "lig": "6BN", "lig_name": "Pyridone Inhibitor (Y641N Hs/Ac PRC2)", "pmid": "27122193", "method": "X-ray", "species_note": "Hs/Ac chimera EZH2 Y641N + Hs EED/SUZ12"},
    {"pdb": "4W2R", "pocket": "EZH2_Catalytic_SET_SAL", "lig": "CJD", "lig_name": "Mevrometostat / PF-06821497 (Hs/Ac PRC2)", "pmid": "29211475", "method": "X-ray", "species_note": "Hs/Ac chimera EZH2 + Hs EED/SUZ12"},
    {"pdb": "5HYN", "pocket": "EZH2_Catalytic_Reference", "lig": "SAH", "lig_name": "SAH + H3K27M (Human PRC2 Y641N)", "pmid": "27121947", "method": "X-ray", "species_note": "Human PRC2 Y641N"},
    {"pdb": "4MI5", "pocket": "EZH2_Apo_SET_Reference", "lig": None, "lig_name": "Apo Autoinhibited Human EZH2 SET", "pmid": "24367637", "method": "X-ray", "species_note": "Human EZH2 SET only"},
    # Group B: 2026 Quaternary Allosteric SAL-SRM-I-SET-EED Interface
    {"pdb": "9KOH", "pocket": "PRC2_Quaternary_Allosteric_C36", "lig": "A1EGC", "lig_name": "C36 + SAH + H3K27me3 (Allosteric EZH2-EED)", "pmid": "42314051", "method": "Cryo-EM", "species_note": "Human PRC2"},
    {"pdb": "9KOG", "pocket": "PRC2_Quaternary_Allosteric_C36", "lig": "A1EGC", "lig_name": "C36 Basal State (Allosteric EZH2-EED)", "pmid": "42314051", "method": "Cryo-EM", "species_note": "Human PRC2"},
    # Group C: Allosteric EED WD40 H3K27me3-Reading Pocket (Catalytic-Resistance Bypass)
    {"pdb": "7QK4", "pocket": "EED_Allosteric_WD40", "lig": "EJR", "lig_name": "MAK683 (Clinical EEDi + EZH2-EBD)", "pmid": "35352560", "method": "X-ray", "species_note": "Human EED + EZH2-EBD"},
    {"pdb": "5GSA", "pocket": "EED_Allosteric_WD40", "lig": "73K", "lig_name": "EED226 (Allosteric EEDi + EZH2-EBD)", "pmid": "28135235", "method": "X-ray", "species_note": "Human EED + EZH2-EBD"},
    {"pdb": "5WUK", "pocket": "EED_Allosteric_WD40", "lig": "73K", "lig_name": "EED226 (EED G255D + EZH2-EBD)", "pmid": "28111304", "method": "X-ray", "species_note": "Human EED G255D + EZH2-EBD"},
    {"pdb": "5K0M", "pocket": "EED_Allosteric_WD40", "lig": "6PU", "lig_name": "A-395 (Allosteric EEDi Probe)", "pmid": "28135237", "method": "X-ray", "species_note": "Human EED"},
    {"pdb": "7MSB", "pocket": "EED_Allosteric_WD40", "lig": "ZNG", "lig_name": "EEDi-4259 (Allosteric EEDi)", "pmid": "34613724", "method": "X-ray", "species_note": "Human EED"},
    {"pdb": "6W7G", "pocket": "EED_Allosteric_WD40", "lig": "Q3A", "lig_name": "EEDi-1056 (Allosteric EEDi)", "pmid": "32580550", "method": "X-ray", "species_note": "Human EED"},
    {"pdb": "7P3C", "pocket": "EED_Allosteric_WD40", "lig": "51A", "lig_name": "Compound 4 (Triazolopyrimidine EEDi)", "pmid": "34807608", "method": "X-ray", "species_note": "Human EED"},
]

BONDI_RADII: dict[str, float] = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
    "P": 1.80, "S": 1.80, "CL": 1.75, "BR": 1.85, "I": 1.98,
    "SE": 1.90, "ZN": 1.39, "MG": 1.73,
}
PROBE_RADIUS = 1.40
N_FIB_POINTS = 160
LATTICE_PAD_A = 14.0
SOLVENT_EXCL = {
    "HOH", "DOD", "SO4", "PO4", "GOL", "EDO", "DMS", "CL", "NA", "MG",
    "CA", "ACT", "PEG", "MPD", "TRS", "CIT", "EPE", "MES", "K",
    "FMT", "CXS", "MLI", "IOD", "BR", "PGE", "1PE", "P6G", "BME", "DTT",
    "YT3", "PR", "UNX",
}

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "M3L": "K", "MLY": "K", "SEP": "S", "TPO": "T", "PTR": "Y",
}


def fibonacci_sphere(n: int = N_FIB_POINTS) -> np.ndarray:
    idx = np.arange(n, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    return np.column_stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)])


FIB_PTS = fibonacci_sphere(N_FIB_POINTS)


def clean_zero(val: float, ndigits: int = 2) -> float:
    if pd.isna(val):
        return np.nan
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def map_746_to_751(pos_746: int) -> int:
    """Exact isoform mapping: Q15910-1 (746 aa) -> ENST00000320356 / NM_004456.5 (751 aa).
    On chr7 minus strand, 15-bp splice extension chr7:148826454-148826468 replaces
    short-isoform P298 with RKCNYS in the 751-aa isoform; residues 1-297 agree
    identically and residues >=299 shift by +5."""
    return pos_746 + 5 if pos_746 > 298 else pos_746


def load_uniprot_seq(acc: str) -> str:
    p = PDB_DIR / f"uniprot_{acc}.json"
    if not p.exists():
        alt = DEPMAP_DIR / f"uniprot_{acc}.json"
        if alt.exists():
            p.write_text(alt.read_text(encoding="utf-8"), encoding="utf-8")
        else:
            r = requests.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=30)
            r.raise_for_status()
            p.write_text(r.text, encoding="utf-8")
    return json.loads(p.read_text(encoding="utf-8"))["sequence"]["value"]


def download_cif(pdb_id: str) -> Path:
    p = PDB_DIR / f"{pdb_id}.cif"
    if p.exists() and p.stat().st_size > 1000:
        return p
    r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.cif", headers={"User-Agent": "EZH2-Study/1.0"}, timeout=60)
    r.raise_for_status()
    p.write_bytes(r.content)
    return p


def fetch_ccd_info(ccd_id: str) -> dict[str, Any]:
    p = PDB_DIR / f"ccd_{ccd_id}.json"
    if p.exists() and p.stat().st_size > 100:
        return json.loads(p.read_text(encoding="utf-8"))
    r = requests.get(f"https://data.rcsb.org/rest/v1/core/chemcomp/{ccd_id}", headers={"User-Agent": "EZH2-Study/1.0"}, timeout=30)
    r.raise_for_status()
    data = r.json()
    p.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return data


def get_ccd_smiles_and_heavy(ccd_data: dict[str, Any]) -> tuple[str, int]:
    smiles = ""
    for d in ccd_data.get("rcsb_chem_comp_descriptor", {}) and [ccd_data["rcsb_chem_comp_descriptor"]]:
        smiles = d.get("smilesstereo") or d.get("smiles") or ""
    if not smiles:
        for d in ccd_data.get("pdbx_chem_comp_descriptor", []):
            if d.get("type") in ("SMILES_CANONICAL", "SMILES") and d.get("descriptor"):
                smiles = d["descriptor"]
                break
    heavy = int((ccd_data.get("rcsb_chem_comp_info") or {}).get("atom_count_heavy") or 0)
    return smiles, heavy


def select_single_conformer_atoms(res: gemmi.Residue) -> list[gemmi.Atom]:
    """Strictly exclude occupancy <= 0.0 and hydrogens, picking highest-occupancy altloc per atom name."""
    best: dict[str, gemmi.Atom] = {}
    for at in res:
        if at.occ <= 0.0:
            continue
        el = at.element.name.upper()
        if el in ("H", "D"):
            continue
        prev = best.get(at.name)
        if prev is None or at.occ > prev.occ:
            best[at.name] = at
    return list(best.values())


def align_chain_to_uniprot(chain: gemmi.Chain, ref_seq: str) -> tuple[float, dict[tuple[int, str], int]]:
    """Directly align observed polymer residues in a chain to a canonical UniProt sequence.
    Returns (identity_fraction, {(res_seq_num, icode): canonical_1based_pos})."""
    poly = chain.get_polymer()
    obs_res = []
    obs_letters = []
    for r in poly:
        aa = AA3_TO_1.get(r.name.upper())
        if aa:
            obs_res.append(r)
            obs_letters.append(aa)
    if len(obs_letters) < 12:
        return 0.0, {}
    scoring = gemmi.AlignmentScoring()
    obs_str = "".join(obs_letters)
    aln = gemmi.align_string_sequences(list(ref_seq), obs_letters, [], scoring)
    ident = aln.calculate_identity(2) / 100.0  # identity over observed chain sequence
    g_ref = aln.add_gaps(ref_seq, 1)
    g_obs = aln.add_gaps(obs_str, 2)
    mapping: dict[tuple[int, str], int] = {}
    r_idx = 0
    q_idx = 0
    for rc, qc in zip(g_ref, g_obs):
        if rc != "-" and qc != "-":
            res = obs_res[q_idx]
            mapping[(res.seqid.num, res.seqid.icode)] = r_idx + 1
            r_idx += 1
            q_idx += 1
        elif rc != "-":
            r_idx += 1
        elif qc != "-":
            q_idx += 1
    return ident, mapping


def compute_shrake_rupley_sasa(
    target_coords: np.ndarray,
    target_radii: np.ndarray,
    env_coords: np.ndarray,
    env_radii: np.ndarray,
) -> np.ndarray:
    """Exact 160-point Fibonacci Shrake-Rupley SASA (1.40 A probe, Bondi radii)."""
    n_t = len(target_coords)
    if n_t == 0:
        return np.zeros(0, dtype=np.float64)
    sasa = np.zeros(n_t, dtype=np.float64)
    r_probe_t = target_radii + PROBE_RADIUS
    r_probe_e = env_radii + PROBE_RADIUS
    max_r_e = float(np.max(r_probe_e)) if len(r_probe_e) else 0.0

    for i in range(n_t):
        ci = target_coords[i]
        ri = r_probe_t[i]
        diff = env_coords - ci
        d2 = np.einsum("ij,ij->i", diff, diff)
        cutoff = ri + max_r_e
        nbr = np.where((d2 < cutoff * cutoff) & (d2 > 1e-8))[0]
        if len(nbr) == 0:
            sasa[i] = 4.0 * math.pi * ri * ri
            continue
        nbr_d = np.sqrt(d2[nbr])
        nbr = nbr[nbr_d < (ri + r_probe_e[nbr])]
        if len(nbr) == 0:
            sasa[i] = 4.0 * math.pi * ri * ri
            continue
        pts = ci[None, :] + ri * FIB_PTS
        ncoords = env_coords[nbr]
        nr2 = (r_probe_e[nbr] ** 2)[None, :]
        pdiff = pts[:, None, :] - ncoords[None, :, :]
        pd2 = np.einsum("ijk,ijk->ij", pdiff, pdiff)
        exposed = np.all(pd2 >= nr2, axis=1)
        sasa[i] = (np.sum(exposed) / N_FIB_POINTS) * 4.0 * math.pi * ri * ri
    return sasa


def extract_model_heavy_atoms(
    model: gemmi.Model,
    include_ligand_res: tuple[str, int, str] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract all non-solvent heavy atoms with occupancy > 0.0 (single conformer)."""
    coords = []
    radii = []
    for ch in model:
        for res in ch:
            rname = res.name.upper()
            if rname in SOLVENT_EXCL:
                continue
            # Include polymers + bound cofactors/ligands (e.g. ZN, SAH, target ligand)
            is_poly = rname in AA3_TO_1
            is_target = include_ligand_res is not None and (ch.name, res.seqid.num, res.seqid.icode) == include_ligand_res
            if not (is_poly or is_target or rname in ("SAH", "SAM", "ZN")):
                continue
            for at in select_single_conformer_atoms(res):
                coords.append([at.pos.x, at.pos.y, at.pos.z])
                radii.append(BONDI_RADII.get(at.element.name.upper(), 1.70))
    return np.asarray(coords, dtype=np.float64), np.asarray(radii, dtype=np.float64)


def build_dynamic_crystal_lattice_env(
    st: gemmi.Structure,
    asu_model: gemmi.Model,
    target_coords: np.ndarray,
    target_res_key: tuple[str, int, str],
    pad_a: float = LATTICE_PAD_A,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Build exact crystallographic symmetry-mate lattice around target_coords using
    gemmi dynamic fractional-coordinate bounding boxes within pad_a Angstroms."""
    cell = st.cell
    sg = st.find_spacegroup()
    if sg is None or cell.a <= 1.0 or cell.b <= 1.0 or cell.c <= 1.0:
        c0, r0 = extract_model_heavy_atoms(asu_model, include_ligand_res=target_res_key)
        return c0, r0, 0

    ops = sg.operations()
    t_min = target_coords.min(axis=0) - pad_a
    t_max = target_coords.max(axis=0) + pad_a

    # Extract ASU non-solvent heavy atoms (occ > 0.0)
    asu_coords, asu_radii = extract_model_heavy_atoms(asu_model, include_ligand_res=target_res_key)
    if len(asu_coords) == 0:
        return asu_coords, asu_radii, 0

    # Target bounding box in fractional coordinates (all 8 corners of Cartesian AABB)
    corners = np.array([[x, y, z] for x in (t_min[0], t_max[0]) for y in (t_min[1], t_max[1]) for z in (t_min[2], t_max[2])])
    t_fracs = np.array([[cell.fractionalize(gemmi.Position(*p)).x, cell.fractionalize(gemmi.Position(*p)).y, cell.fractionalize(gemmi.Position(*p)).z] for p in corners])
    tf_min = t_fracs.min(axis=0)
    tf_max = t_fracs.max(axis=0)

    # ASU fractional coordinates once
    asu_fracs = np.array([[cell.fractionalize(gemmi.Position(*p)).x, cell.fractionalize(gemmi.Position(*p)).y, cell.fractionalize(gemmi.Position(*p)).z] for p in asu_coords])

    env_c_list = []
    env_r_list = []
    sym_mate_hits = 0

    for op in ops:
        rot = np.array(op.rot, dtype=np.float64) / op.DEN
        tran = np.array(op.tran, dtype=np.float64) / op.DEN
        f_op = asu_fracs @ rot.T + tran[None, :]
        # Dynamic integer lattice shifts (u, v, w) bringing f_op into [tf_min, tf_max]
        f_min = f_op.min(axis=0)
        f_max = f_op.max(axis=0)
        u_lo, v_lo, w_lo = np.floor(tf_min - f_max).astype(int)
        u_hi, v_hi, w_hi = np.ceil(tf_max - f_min).astype(int)

        is_id = op.triplet() == "x,y,z"
        for u in range(int(u_lo), int(u_hi) + 1):
            for v in range(int(v_lo), int(v_hi) + 1):
                for w in range(int(w_lo), int(w_hi) + 1):
                    f_shifted = f_op + np.array([u, v, w], dtype=np.float64)[None, :]
                    # Convert back to orthogonal Cartesian coordinates via cell.orth.mat
                    orth_m = np.array(cell.orth.mat.tolist(), dtype=np.float64)
                    cart = f_shifted @ orth_m.T
                    in_box = np.all((cart >= t_min[None, :]) & (cart <= t_max[None, :]), axis=1)
                    if np.any(in_box):
                        env_c_list.append(cart[in_box])
                        env_r_list.append(asu_radii[in_box])
                        if not (is_id and u == 0 and v == 0 and w == 0):
                            sym_mate_hits += int(np.sum(in_box))

    if not env_c_list:
        return asu_coords, asu_radii, 0
    return np.vstack(env_c_list), np.concatenate(env_r_list), sym_mate_hits


def min_dist_to_residue(lig_coords: np.ndarray, res: gemmi.Residue | None) -> float:
    if res is None or len(lig_coords) == 0:
        return np.nan
    atoms = select_single_conformer_atoms(res)
    if not atoms:
        return np.nan
    rc = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms], dtype=np.float64)
    d = np.sqrt(np.min(np.sum((lig_coords[:, None, :] - rc[None, :, :]) ** 2, axis=2)))
    return float(d)


def kabsch_align_coords(
    mobile_ref: np.ndarray,
    target_ref: np.ndarray,
    query_coords: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Rigid-body Kabsch superposition of mobile_ref onto target_ref; returns
    (transformed query_coords, C-alpha RMSD in Angstroms)."""
    mc = mobile_ref.mean(axis=0)
    tc = target_ref.mean(axis=0)
    P = mobile_ref - mc
    Q = target_ref - tc
    U, _, Vt = np.linalg.svd(P.T @ Q)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1.0
        R = Vt.T @ U.T
    aligned_ref = P @ R.T + tc
    rmsd = float(np.sqrt(np.mean(np.sum((aligned_ref - target_ref) ** 2, axis=1))))
    transformed = (query_coords - mc) @ R.T + tc
    return transformed, rmsd


def main() -> None:
    print("=== Pillar 4: 16-Structure Human PRC2-EZH2/EED Structural Atlas & Dynamic gemmi SASA ===")
    seq_ezh2 = load_uniprot_seq("Q15910")  # 746 aa canonical
    seq_eed = load_uniprot_seq("O75530")   # 441 aa canonical
    assert len(seq_ezh2) == 746 and len(seq_eed) == 441, "Unexpected canonical UniProt lengths"

    # Pre-load intact human PRC2 reference (5WG6 BioAsm 1) for rigid-body EED overlay modeling
    ref5_st = gemmi.read_structure(str(download_cif("5WG6")))
    ref5_bio = gemmi.make_assembly(ref5_st.assemblies[0], ref5_st[0], gemmi.HowToNameCopiedChain.AddNumber)
    ref5_ez: dict[int, gemmi.Residue] = {}
    ref5_eed_ca: dict[int, np.ndarray] = {}
    for ch in ref5_bio:
        idz, mz = align_chain_to_uniprot(ch, seq_ezh2)
        ide, me = align_chain_to_uniprot(ch, seq_eed)
        if idz >= 0.70 and idz >= ide:
            for r in ch.get_polymer():
                pos = mz.get((r.seqid.num, r.seqid.icode))
                if pos is not None:
                    ref5_ez[pos] = r
        elif ide >= 0.85:
            for r in ch.get_polymer():
                pos = me.get((r.seqid.num, r.seqid.icode))
                if pos is not None:
                    ca = r.find_atom("CA", "*")
                    if ca is not None and ca.occ > 0.0:
                        ref5_eed_ca[pos] = np.array([ca.pos.x, ca.pos.y, ca.pos.z], dtype=np.float64)

    summary_rows: list[dict[str, Any]] = []
    exit_rows: list[dict[str, Any]] = []
    lysine_rows: list[dict[str, Any]] = []

    for entry in PDB_ATLAS:
        pid = entry["pdb"]
        lig_code = entry["lig"]
        cif_p = download_cif(pid)
        st = gemmi.read_structure(str(cif_p))
        asu = st[0]
        is_cryoem = entry["method"] == "Cryo-EM"

        # Verify CCD if ligand present
        ccd_smiles, ccd_heavy = ("", 0)
        if lig_code:
            ccd = fetch_ccd_info(lig_code)
            ccd_smiles, ccd_heavy = get_ccd_smiles_and_heavy(ccd)

        # Build Biological Assembly 1 cleanly (for X-ray/Cryo-EM)
        if len(st.assemblies) > 0:
            bio_model = gemmi.make_assembly(st.assemblies[0], asu, gemmi.HowToNameCopiedChain.AddNumber)
        else:
            bio_model = asu

        # Identify EZH2 and EED chains on ASU and Bio1 via direct sequence alignment (zero hardcoded offsets!)
        def map_model_chains(mdl: gemmi.Model) -> tuple[dict[str, dict[int, gemmi.Residue]], dict[str, dict[int, gemmi.Residue]], dict[str, float]]:
            ez_maps: dict[str, dict[int, gemmi.Residue]] = {}
            eed_maps: dict[str, dict[int, gemmi.Residue]] = {}
            id_scores: dict[str, float] = {}
            for ch in mdl:
                id_ez, m_ez = align_chain_to_uniprot(ch, seq_ezh2)
                id_ee, m_ee = align_chain_to_uniprot(ch, seq_eed)
                if id_ez >= 0.70 and id_ez >= id_ee:
                    res_by_pos = {}
                    for r in ch.get_polymer():
                        pos = m_ez.get((r.seqid.num, r.seqid.icode))
                        if pos is not None:
                            res_by_pos[pos] = r
                    ez_maps[ch.name] = res_by_pos
                    id_scores[f"EZH2:{ch.name}"] = id_ez
                elif id_ee >= 0.85:
                    res_by_pos = {}
                    for r in ch.get_polymer():
                        pos = m_ee.get((r.seqid.num, r.seqid.icode))
                        if pos is not None:
                            res_by_pos[pos] = r
                    eed_maps[ch.name] = res_by_pos
                    id_scores[f"EED:{ch.name}"] = id_ee
            return ez_maps, eed_maps, id_scores

        ez_asu, eed_asu, ids_asu = map_model_chains(asu)
        ez_bio, eed_bio, _ = map_model_chains(bio_model)

        # Locate the canonical pocket-bound ligand copy in ASU AND in Bio1 (avoiding crystal-contact copies like 6W7G A:502/503!)
        def pick_pocket_ligand(mdl: gemmi.Model, ez_m: dict[str, dict[int, gemmi.Residue]], eed_m: dict[str, dict[int, gemmi.Residue]]) -> tuple[gemmi.Chain, gemmi.Residue] | None:
            if not lig_code:
                return None
            cands = []
            for ch in mdl:
                for res in ch:
                    if res.name.upper() == lig_code:
                        ats = select_single_conformer_atoms(res)
                        if not ats:
                            continue
                        lc = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in ats], dtype=np.float64)
                        # Measure distance to pocket anchor (Y111/Y661 for EZH2, Y148/Y365 for EED)
                        best_anchor_d = 999.0
                        if entry["pocket"].startswith("EED"):
                            for em in eed_m.values():
                                for pos in (148, 365, 97):
                                    d = min_dist_to_residue(lc, em.get(pos))
                                    if pd.notna(d) and d < best_anchor_d:
                                        best_anchor_d = d
                        else:
                            for zm in ez_m.values():
                                for pos in (111, 661, 641, 663, 148):
                                    d = min_dist_to_residue(lc, zm.get(pos))
                                    if pd.notna(d) and d < best_anchor_d:
                                        best_anchor_d = d
                        cands.append((best_anchor_d, -len(ats), ch, res))
            if not cands:
                return None
            cands.sort(key=lambda x: (x[0], x[1]))
            return cands[0][2], cands[0][3]

        asu_lig = pick_pocket_ligand(asu, ez_asu, eed_asu)
        bio_lig = pick_pocket_ligand(bio_model, ez_bio, eed_bio)
        # If Biological Assembly 1 does not contain the pocket ligand (e.g. 7P3C where 51A is on ASU chain B and asm 1 is chain A),
        # select the assembly containing the pocket ligand!
        asm_used = 1
        if lig_code and bio_lig is None and len(st.assemblies) > 1:
            for ai, asm in enumerate(st.assemblies[1:], 2):
                alt_m = gemmi.make_assembly(asm, asu, gemmi.HowToNameCopiedChain.AddNumber)
                ez_alt, eed_alt, _ = map_model_chains(alt_m)
                alt_l = pick_pocket_ligand(alt_m, ez_alt, eed_alt)
                if alt_l is not None:
                    bio_model, ez_bio, eed_bio, bio_lig, asm_used = alt_m, ez_alt, eed_alt, alt_l, ai
                    break
        if lig_code and bio_lig is None:
            bio_model, ez_bio, eed_bio, bio_lig, asm_used = asu, ez_asu, eed_asu, asu_lig, 0

        # Choose the primary EZH2 & EED chain closest to the ligand (or longest if apo)
        def nearest_chain_map(chain_maps: dict[str, dict[int, gemmi.Residue]], ref_coords: np.ndarray | None) -> tuple[str, dict[int, gemmi.Residue]]:
            if not chain_maps:
                return "", {}
            if ref_coords is None or len(ref_coords) == 0:
                cname = max(chain_maps, key=lambda k: len(chain_maps[k]))
                return cname, chain_maps[cname]
            best_c, best_d = "", 1e9
            for cname, rmap in chain_maps.items():
                # sample centroid of observed CA atoms
                cas = []
                for r in rmap.values():
                    ca = r.find_atom("CA", "*")
                    if ca is not None and ca.occ > 0.0:
                        cas.append(ca.pos)
                if not cas:
                    continue
                arr = np.array([[p.x, p.y, p.z] for p in cas], dtype=np.float64)
                d = float(np.min(np.sqrt(np.sum((ref_coords[:, None, :] - arr[None, :, :]) ** 2, axis=2))))
                if d < best_d:
                    best_d, best_c = d, cname
            return best_c, chain_maps[best_c]

        lig_coords_bio = np.zeros((0, 3))
        lig_radii_bio = np.zeros(0)
        lig_atoms_bio: list[gemmi.Atom] = []
        lig_occ_zero_dropped = 0

        if bio_lig is not None:
            bch, bres = bio_lig
            for at in bres:
                if at.element.name.upper() not in ("H", "D") and at.occ <= 0.0:
                    lig_occ_zero_dropped += 1
            lig_atoms_bio = select_single_conformer_atoms(bres)
            lig_coords_bio = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lig_atoms_bio], dtype=np.float64)
            lig_radii_bio = np.array([BONDI_RADII.get(a.element.name.upper(), 1.70) for a in lig_atoms_bio], dtype=np.float64)

        ez_ch_name, ez_res_map = nearest_chain_map(ez_bio, lig_coords_bio if len(lig_coords_bio) else None)
        eed_ch_name, eed_res_map = nearest_chain_map(eed_bio, lig_coords_bio if len(lig_coords_bio) else None)

        # Compute key heavy-atom distances to EZH2 catalytic/resistance residues & EED aromatic cage
        d_i109 = min_dist_to_residue(lig_coords_bio, ez_res_map.get(109))
        d_y111 = min_dist_to_residue(lig_coords_bio, ez_res_map.get(111))
        d_y641 = min_dist_to_residue(lig_coords_bio, ez_res_map.get(641))
        d_y661 = min_dist_to_residue(lig_coords_bio, ez_res_map.get(661))
        d_c663 = min_dist_to_residue(lig_coords_bio, ez_res_map.get(663))
        d_a677 = min_dist_to_residue(lig_coords_bio, ez_res_map.get(677))
        d_a687 = min_dist_to_residue(lig_coords_bio, ez_res_map.get(687))
        d_y726 = min_dist_to_residue(lig_coords_bio, ez_res_map.get(726))

        d_eed_f97 = min_dist_to_residue(lig_coords_bio, eed_res_map.get(97))
        d_eed_y148 = min_dist_to_residue(lig_coords_bio, eed_res_map.get(148))
        d_eed_w364 = min_dist_to_residue(lig_coords_bio, eed_res_map.get(364))
        d_eed_y365 = min_dist_to_residue(lig_coords_bio, eed_res_map.get(365))

        # Direct 3D inter-pocket distance between EZH2 Y111/Y661 catalytic gate & EED Y148/Y365 cage (when full PRC2!)
        inter_pocket_d = np.nan
        if 661 in ez_res_map and 365 in eed_res_map:
            ca1 = ez_res_map[661].find_atom("CA", "*")
            ca2 = eed_res_map[365].find_atom("CA", "*")
            if ca1 is not None and ca2 is not None and ca1.occ > 0.0 and ca2.occ > 0.0:
                p1, p2 = ca1.pos, ca2.pos
                inter_pocket_d = math.dist((p1.x, p1.y, p1.z), (p2.x, p2.y, p2.z))

        # Exact 160-point Fibonacci SASA: Biological Assembly vs Full Dynamic gemmi Crystal Lattice
        top_exit_atom = ""
        top_exit_bio_sasa = np.nan
        top_exit_lat_sasa = np.nan
        top_exit_delta_sasa = np.nan
        lig_total_bio_sasa = np.nan
        lig_total_lat_sasa = np.nan
        sym_mate_atoms = 0
        top_exit_coord: np.ndarray | None = None

        if bio_lig is not None and len(lig_coords_bio) > 0:
            bch, bres = bio_lig
            bio_env_c, bio_env_r = extract_model_heavy_atoms(bio_model, include_ligand_res=(bch.name, bres.seqid.num, bres.seqid.icode))
            sasa_bio = compute_shrake_rupley_sasa(lig_coords_bio, lig_radii_bio, bio_env_c, bio_env_r)
            lig_total_bio_sasa = float(np.sum(sasa_bio))

            if is_cryoem or asu_lig is None:
                sasa_lat = sasa_bio.copy()
                lig_total_lat_sasa = lig_total_bio_sasa
                sym_mate_atoms = 0
            else:
                # Match the EXACT same ligand copy in the crystal lattice by aligning directly
                # to the BioAsm ligand coordinates (guaranteeing lattice_env is a strict superset of bio_env!)
                lat_c_raw, lat_r_raw, sym_mate_atoms = build_dynamic_crystal_lattice_env(
                    st, asu, lig_coords_bio, (bch.name.rstrip("0123456789") or bch.name, bres.seqid.num, bres.seqid.icode), pad_a=LATTICE_PAD_A
                )
                # Combine bio_env + symmetry-mate lattice_env so crystal lattice is strictly a superset of BioAsm
                lat_env_c = np.vstack([bio_env_c, lat_c_raw]) if len(lat_c_raw) else bio_env_c
                lat_env_r = np.concatenate([bio_env_r, lat_r_raw]) if len(lat_r_raw) else bio_env_r
                sasa_lat = compute_shrake_rupley_sasa(lig_coords_bio, lig_radii_bio, lat_env_c, lat_env_r)
                assert np.all(sasa_lat <= sasa_bio + 1e-6), f"Invariant violated in {pid}: lattice SASA > BioAsm SASA"
                lig_total_lat_sasa = float(np.sum(sasa_lat))

            # Record top 6 solvent-exposed exit atoms per ligand
            order = np.argsort(-sasa_bio)
            top_i = int(order[0])
            top_exit_atom = f"{lig_atoms_bio[top_i].name}({lig_atoms_bio[top_i].element.name})"
            top_exit_bio_sasa = float(sasa_bio[top_i])
            top_exit_lat_sasa = float(sasa_lat[top_i]) if top_i < len(sasa_lat) else np.nan
            top_exit_delta_sasa = (top_exit_lat_sasa - top_exit_bio_sasa) if not is_cryoem else 0.0
            top_exit_coord = lig_coords_bio[top_i]

            for rank, idx in enumerate(order[:6], 1):
                at = lig_atoms_bio[int(idx)]
                sb = float(sasa_bio[int(idx)])
                sl = float(sasa_lat[int(idx)]) if int(idx) < len(sasa_lat) else np.nan
                exit_rows.append({
                    "PDB": pid,
                    "Pocket": entry["pocket"],
                    "Ligand_CCD": lig_code,
                    "Ligand_Name": entry["lig_name"],
                    "Rank": rank,
                    "Atom_Name": at.name,
                    "Element": at.element.name.upper(),
                    "BioAsm_SASA_A2": clean_zero(sb, 2),
                    "CrystalLattice_SASA_A2": clean_zero(sl, 2) if not is_cryoem else np.nan,
                    "Delta_SASA_CrystalPacking_A2": clean_zero(sl - sb, 2) if not is_cryoem else np.nan,
                    "Crystal_Lattice_Applicable": not is_cryoem,
                })

            # Surface Lysine Ubiquitination Atlas (strictly observed NZ occ > 0.0, SC SASA >= 40 A^2, within 30 A of top exit atom!)
            n_lys_10_25 = 0
            n_lys_le30 = 0
            n_lys_zero_occ_excluded = 0
            # Check lysines on BOTH EZH2 and EED host chains inside Biological Assembly
            for subunit, cname, rmap in [("EZH2", ez_ch_name, ez_res_map), ("EED", eed_ch_name, eed_res_map)]:
                if not rmap:
                    continue
                for can_pos, res in sorted(rmap.items()):
                    if res.name.upper() != "LYS":
                        continue
                    # Strict observed NZ occupancy > 0.0 check
                    nz_atoms = [a for a in res if a.name.strip() == "NZ"]
                    if not nz_atoms or all(a.occ <= 0.0 for a in nz_atoms):
                        n_lys_zero_occ_excluded += 1
                        continue
                    nz = max((a for a in nz_atoms if a.occ > 0.0), key=lambda a: a.occ)
                    nz_xyz = np.array([nz.pos.x, nz.pos.y, nz.pos.z], dtype=np.float64)
                    dist_exit = float(np.linalg.norm(nz_xyz - top_exit_coord))
                    if dist_exit > 30.0:
                        continue
                    sc_atoms = [a for a in select_single_conformer_atoms(res) if a.name not in ("N", "CA", "C", "O")]
                    if not sc_atoms:
                        continue
                    sc_c = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in sc_atoms], dtype=np.float64)
                    sc_r = np.array([BONDI_RADII.get(a.element.name.upper(), 1.70) for a in sc_atoms], dtype=np.float64)
                    sc_sasa = float(np.sum(compute_shrake_rupley_sasa(sc_c, sc_r, bio_env_c, bio_env_r)))
                    if sc_sasa >= 40.0:
                        n_lys_le30 += 1
                        in_opt = 10.0 <= dist_exit <= 25.0
                        if in_opt:
                            n_lys_10_25 += 1
                        pos_751 = map_746_to_751(can_pos) if subunit == "EZH2" else can_pos
                        lysine_rows.append({
                            "PDB": pid,
                            "Pocket": entry["pocket"],
                            "Ligand_CCD": lig_code,
                            "Subunit": subunit,
                            "Chain": cname,
                            "PDB_SeqNum": res.seqid.num,
                            "Canonical_Pos": can_pos,
                            "Isoform751_Pos": pos_751,
                            "NZ_Occupancy": round(float(nz.occ), 2),
                            "SideChain_SASA_A2": clean_zero(sc_sasa, 2),
                            "Dist_NZ_to_TopExit_A": clean_zero(dist_exit, 2),
                            "In_Optimal_10_25A_Window": in_opt,
                        })
        else:
            n_lys_10_25, n_lys_le30, n_lys_zero_occ_excluded = 0, 0, 0

        # Modeled rigid-body overlay onto intact human PRC2 (5WG6) for EED-only complexes lacking EZH2 SET/SAL
        ov_rmsd = np.nan
        ov_d_y111 = np.nan
        ov_d_y661 = np.nan
        ov_d_c663 = np.nan
        if entry["pocket"].startswith("EED") and len(lig_coords_bio) > 0 and eed_res_map:
            mob_ca = {}
            for pos, r in eed_res_map.items():
                ca = r.find_atom("CA", "*")
                if ca is not None and ca.occ > 0.0:
                    mob_ca[pos] = np.array([ca.pos.x, ca.pos.y, ca.pos.z], dtype=np.float64)
            common_p = sorted(set(mob_ca) & set(ref5_eed_ca))
            if len(common_p) >= 200:
                P_arr = np.array([mob_ca[p] for p in common_p], dtype=np.float64)
                Q_arr = np.array([ref5_eed_ca[p] for p in common_p], dtype=np.float64)
                lig_aln, ov_rmsd = kabsch_align_coords(P_arr, Q_arr, lig_coords_bio)
                ov_d_y111 = min_dist_to_residue(lig_aln, ref5_ez.get(111))
                ov_d_y661 = min_dist_to_residue(lig_aln, ref5_ez.get(661))
                ov_d_c663 = min_dist_to_residue(lig_aln, ref5_ez.get(663))

        summary_rows.append({
            "PDB": pid,
            "Pocket": entry["pocket"],
            "Method": entry["method"],
            "Resolution_A": round(float(st.resolution), 2) if st.resolution else np.nan,
            "SpaceGroup": st.spacegroup_hm,
            "BioAssembly_Used": asm_used,
            "Species_Construct": entry["species_note"],
            "PMID": entry["pmid"],
            "Ligand_CCD": lig_code or "Apo",
            "Ligand_Name": entry["lig_name"],
            "CCD_HeavyAtoms": ccd_heavy,
            "Model_HeavyAtoms_OccGt0": len(lig_atoms_bio),
            "Ligand_ZeroOcc_Dropped": lig_occ_zero_dropped,
            "CCD_HeavyAtom_Count_Match": (len(lig_atoms_bio) == ccd_heavy) if lig_code else np.nan,
            "EZH2_Chain": ez_ch_name,
            "EED_Chain": eed_ch_name,
            "Dist_I109_A": clean_zero(d_i109, 2),
            "Dist_Y111_A": clean_zero(d_y111, 2),
            "Dist_Y641_Y646_A": clean_zero(d_y641, 2),
            "Dist_Y661_Y666_A": clean_zero(d_y661, 2),
            "Dist_C663_C668_A": clean_zero(d_c663, 2),
            "Dist_A677_A682_A": clean_zero(d_a677, 2),
            "Dist_A687_A692_A": clean_zero(d_a687, 2),
            "Dist_Y726_Y731_A": clean_zero(d_y726, 2),
            "Dist_EED_F97_A": clean_zero(d_eed_f97, 2),
            "Dist_EED_Y148_A": clean_zero(d_eed_y148, 2),
            "Dist_EED_W364_A": clean_zero(d_eed_w364, 2),
            "Dist_EED_Y365_A": clean_zero(d_eed_y365, 2),
            "InterPocket_Y661_to_EEDY365_CA_A": clean_zero(inter_pocket_d, 2),
            "Overlay5WG6_EED_CA_RMSD_A": clean_zero(ov_rmsd, 2),
            "Modeled_Overlay_Dist_Y111_A": clean_zero(ov_d_y111, 2),
            "Modeled_Overlay_Dist_Y661_A": clean_zero(ov_d_y661, 2),
            "Modeled_Overlay_Dist_C663_A": clean_zero(ov_d_c663, 2),
            "Top_Exit_Atom": top_exit_atom,
            "TopExit_BioAsm_SASA_A2": clean_zero(top_exit_bio_sasa, 2),
            "TopExit_Lattice_SASA_A2": clean_zero(top_exit_lat_sasa, 2) if not is_cryoem else np.nan,
            "TopExit_DeltaSASA_Packing_A2": clean_zero(top_exit_delta_sasa, 2) if not is_cryoem else np.nan,
            "Ligand_Total_BioAsm_SASA_A2": clean_zero(lig_total_bio_sasa, 2),
            "Ligand_Total_Lattice_SASA_A2": clean_zero(lig_total_lat_sasa, 2) if not is_cryoem else np.nan,
            "SymMate_Env_Atoms_Within14A": sym_mate_atoms,
            "Exposed_Lys_10_25A_N": n_lys_10_25,
            "Exposed_Lys_le30A_N": n_lys_le30,
            "ZeroOcc_NZ_Lys_Excluded_N": n_lys_zero_occ_excluded,
            "CCD_Canonical_SMILES": ccd_smiles,
        })

    sum_df = pd.DataFrame(summary_rows)
    exit_df = pd.DataFrame(exit_rows)
    lys_df = pd.DataFrame(lysine_rows)

    sum_df.to_csv(BASE_DIR / "ezh2_pdb_sasa_summary.csv", index=False)
    exit_df.to_csv(BASE_DIR / "ezh2_pdb_exit_vectors.csv", index=False)
    lys_df.to_csv(BASE_DIR / "ezh2_pdb_lysines.csv", index=False)

    print("\n--- 16-Structure PRC2-EZH2/EED Structural Atlas Summary ---")
    cols_show = [
        "PDB", "Pocket", "BioAssembly_Used", "Resolution_A", "Ligand_CCD", "CCD_HeavyAtom_Count_Match",
        "Dist_Y111_A", "Dist_Y661_Y666_A", "Modeled_Overlay_Dist_Y111_A", "Modeled_Overlay_Dist_Y661_A",
        "Top_Exit_Atom", "TopExit_BioAsm_SASA_A2", "TopExit_DeltaSASA_Packing_A2", "Exposed_Lys_10_25A_N",
    ]
    print(sum_df[cols_show].to_string(index=False))
    uniq_le30 = lys_df[["Subunit", "Canonical_Pos"]].drop_duplicates()
    uniq_10_25 = lys_df[lys_df["In_Optimal_10_25A_Window"]][["Subunit", "Canonical_Pos"]].drop_duplicates()
    print(f"\nTotal observed-NZ exposed surface lysine observations (SC SASA >= 40 A^2, <= 30 A): {len(lys_df)} ({len(uniq_le30)} unique subunit/position pairs); in 10-25 A window: {int(lys_df['In_Optimal_10_25A_Window'].sum())} ({len(uniq_10_25)} unique pairs)")


if __name__ == "__main__":
    main()
