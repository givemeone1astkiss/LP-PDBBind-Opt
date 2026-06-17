"""Structure parsing, ligand graph construction, and pocket extraction."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdmolops

from .constants import ATOMIC_NUMBERS, BACKBONE_ATOMS, WATER_RESIDUES
from .errors import LigandGraphError, PocketExtractionError, StructureParseError


@dataclass(frozen=True)
class LigandData:
    pos: np.ndarray
    element: np.ndarray
    formal_charge: np.ndarray
    aromatic: np.ndarray
    bond_index: np.ndarray
    bond_type: np.ndarray
    smiles: str
    n_heavy_atoms: int
    element_symbols: list[str]
    center: np.ndarray


@dataclass(frozen=True)
class ProteinData:
    pos: np.ndarray
    element: np.ndarray
    atom_name: list[str]
    residue_name: list[str]
    residue_id: list[str]
    chain_id: list[str]
    is_backbone: np.ndarray
    residue_key: list[str]


def _bond_code(bond: Chem.Bond) -> int:
    bond_type = bond.GetBondType()
    if bond_type == Chem.BondType.SINGLE:
        return 1
    if bond_type == Chem.BondType.DOUBLE:
        return 2
    if bond_type == Chem.BondType.TRIPLE:
        return 3
    if bond_type == Chem.BondType.AROMATIC:
        return 4
    return 1


def parse_ligand(
    path: Path,
    *,
    sanitize: bool,
    include_hydrogens: bool,
    allowed_elements: set[str],
    min_heavy_atoms: int,
    max_heavy_atoms: int,
    require_connected: bool,
) -> LigandData:
    try:
        if path.suffix.lower() == ".sdf":
            supplier = Chem.SDMolSupplier(str(path), sanitize=sanitize, removeHs=not include_hydrogens)
            mol = next((m for m in supplier if m is not None), None)
        elif path.suffix.lower() == ".mol2":
            mol = Chem.MolFromMol2File(str(path), sanitize=sanitize, removeHs=not include_hydrogens)
        else:
            mol = Chem.MolFromPDBFile(str(path), sanitize=sanitize, removeHs=not include_hydrogens)
    except Exception as exc:  # noqa: BLE001 - RDKit raises several exception classes.
        raise StructureParseError(f"ligand_parse_failed: {path}: {exc}") from exc

    if mol is None:
        raise StructureParseError(f"ligand_parse_failed: {path}")
    if not sanitize:
        try:
            Chem.SanitizeMol(mol)
        except Exception as exc:  # noqa: BLE001
            raise LigandGraphError(f"ligand_sanitize_failed: {path}: {exc}") from exc
    if mol.GetNumConformers() == 0:
        raise StructureParseError(f"invalid_coordinates: ligand has no conformer: {path}")

    if require_connected and len(rdmolops.GetMolFrags(mol)) != 1:
        raise LigandGraphError("ligand_graph_disconnected")

    conformer = mol.GetConformer()
    positions: list[list[float]] = []
    elements: list[int] = []
    element_symbols: list[str] = []
    formal_charges: list[int] = []
    aromatic: list[bool] = []
    heavy_count = 0

    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol()
        if symbol not in allowed_elements:
            raise LigandGraphError(f"unsupported_ligand_element:{symbol}")
        atomic_number = atom.GetAtomicNum()
        if atomic_number > 1:
            heavy_count += 1
        point = conformer.GetAtomPosition(atom.GetIdx())
        xyz = [float(point.x), float(point.y), float(point.z)]
        if not np.isfinite(xyz).all():
            raise StructureParseError("invalid_coordinates")
        positions.append(xyz)
        elements.append(atomic_number)
        element_symbols.append(symbol)
        formal_charges.append(int(atom.GetFormalCharge()))
        aromatic.append(bool(atom.GetIsAromatic()))

    if heavy_count < min_heavy_atoms:
        raise LigandGraphError("ligand_too_small")
    if heavy_count > max_heavy_atoms:
        raise LigandGraphError("ligand_too_large")

    edges: list[tuple[int, int]] = []
    edge_types: list[int] = []
    for bond in mol.GetBonds():
        begin = bond.GetBeginAtomIdx()
        end = bond.GetEndAtomIdx()
        code = _bond_code(bond)
        edges.append((begin, end))
        edge_types.append(code)
        edges.append((end, begin))
        edge_types.append(code)

    pos = np.asarray(positions, dtype=np.float32)
    heavy_mask = np.asarray(elements) > 1
    center = pos[heavy_mask].mean(axis=0).astype(np.float32)
    smiles = Chem.MolToSmiles(mol, canonical=True)
    return LigandData(
        pos=pos,
        element=np.asarray(elements, dtype=np.int64),
        formal_charge=np.asarray(formal_charges, dtype=np.int64),
        aromatic=np.asarray(aromatic, dtype=bool),
        bond_index=np.asarray(edges, dtype=np.int64).T if edges else np.zeros((2, 0), dtype=np.int64),
        bond_type=np.asarray(edge_types, dtype=np.int64),
        smiles=smiles,
        n_heavy_atoms=heavy_count,
        element_symbols=element_symbols,
        center=center,
    )


def _guess_element(line: str, atom_name: str) -> str:
    raw = line[76:78].strip()
    if raw:
        return raw[:1].upper() + raw[1:].lower()
    stripped = "".join(ch for ch in atom_name if ch.isalpha())
    if not stripped:
        return ""
    if len(stripped) >= 2 and stripped[:2].capitalize() in ATOMIC_NUMBERS:
        return stripped[:2].capitalize()
    return stripped[0].upper()


def parse_protein_pdb(path: Path, *, keep_water: bool, keep_hetero_atoms: bool) -> ProteinData:
    positions: list[list[float]] = []
    elements: list[int] = []
    atom_names: list[str] = []
    residue_names: list[str] = []
    residue_ids: list[str] = []
    chain_ids: list[str] = []
    backbone: list[bool] = []
    residue_keys: list[str] = []

    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError as exc:
        raise StructureParseError(f"protein_parse_failed: {path}: {exc}") from exc

    for line in lines:
        record = line[:6].strip()
        if record == "HETATM" and not keep_hetero_atoms:
            continue
        if record not in {"ATOM", "HETATM"}:
            continue
        residue_name = line[17:20].strip()
        if residue_name in WATER_RESIDUES and not keep_water:
            continue
        atom_name = line[12:16].strip()
        element = _guess_element(line, atom_name)
        if element == "H":
            continue
        if element not in ATOMIC_NUMBERS:
            if record == "HETATM":
                continue
            element = atom_name[0].upper()
        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError as exc:
            raise StructureParseError(f"protein_parse_failed: invalid coordinates in {path}") from exc
        if not np.isfinite([x, y, z]).all():
            raise StructureParseError("invalid_coordinates")

        chain = line[21].strip()
        residue_seq = line[22:26].strip()
        insertion = line[26].strip()
        residue_id = f"{residue_seq}{insertion}".strip()
        residue_key = f"{chain}:{residue_id}:{residue_name}"
        positions.append([x, y, z])
        elements.append(ATOMIC_NUMBERS.get(element, 0))
        atom_names.append(atom_name)
        residue_names.append(residue_name)
        residue_ids.append(residue_id)
        chain_ids.append(chain)
        backbone.append(atom_name in BACKBONE_ATOMS)
        residue_keys.append(residue_key)

    if not positions:
        raise StructureParseError(f"protein_parse_failed: no atoms retained: {path}")

    return ProteinData(
        pos=np.asarray(positions, dtype=np.float32),
        element=np.asarray(elements, dtype=np.int64),
        atom_name=atom_names,
        residue_name=residue_names,
        residue_id=residue_ids,
        chain_id=chain_ids,
        is_backbone=np.asarray(backbone, dtype=bool),
        residue_key=residue_keys,
    )


def extract_residue_pocket(protein: ProteinData, ligand_pos: np.ndarray, radius: float) -> ProteinData:
    if protein.pos.size == 0 or ligand_pos.size == 0:
        raise PocketExtractionError("empty_pocket")
    close_residues: set[str] = set()
    radius2 = radius * radius
    chunk = 512
    for start in range(0, protein.pos.shape[0], chunk):
        coords = protein.pos[start : start + chunk]
        diff = coords[:, None, :] - ligand_pos[None, :, :]
        close = np.any(np.sum(diff * diff, axis=2) <= radius2, axis=1)
        for offset in np.flatnonzero(close):
            close_residues.add(protein.residue_key[start + int(offset)])
    mask = np.asarray([key in close_residues for key in protein.residue_key], dtype=bool)
    if not mask.any():
        raise PocketExtractionError("empty_pocket")
    indices = np.flatnonzero(mask)
    return ProteinData(
        pos=protein.pos[indices],
        element=protein.element[indices],
        atom_name=[protein.atom_name[i] for i in indices],
        residue_name=[protein.residue_name[i] for i in indices],
        residue_id=[protein.residue_id[i] for i in indices],
        chain_id=[protein.chain_id[i] for i in indices],
        is_backbone=protein.is_backbone[indices],
        residue_key=[protein.residue_key[i] for i in indices],
    )


def centered_sample(
    *,
    pdb_id: str,
    split: str,
    ligand: LigandData,
    pocket: ProteinData,
    affinity: float | None,
    lp_metadata: dict[str, Any],
    structure_metadata: dict[str, Any],
) -> dict[str, Any]:
    center = ligand.center.astype(np.float32)
    ligand_pos = (ligand.pos - center).astype(np.float32)
    protein_pos = (pocket.pos - center).astype(np.float32)
    return {
        "id": pdb_id,
        "pdb_id": pdb_id,
        "split": split,
        "protein_pos": protein_pos,
        "protein_element": pocket.element.astype(np.int64),
        "protein_atom_name": pocket.atom_name,
        "protein_residue_name": pocket.residue_name,
        "protein_residue_id": pocket.residue_id,
        "protein_chain_id": pocket.chain_id,
        "protein_is_backbone": pocket.is_backbone,
        "ligand_pos": ligand_pos,
        "ligand_element": ligand.element.astype(np.int64),
        "ligand_formal_charge": ligand.formal_charge.astype(np.int64),
        "ligand_aromatic": ligand.aromatic,
        "ligand_bond_index": ligand.bond_index.astype(np.int64),
        "ligand_bond_type": ligand.bond_type.astype(np.int64),
        "ligand_smiles": ligand.smiles,
        "center": center,
        "affinity": affinity,
        "source": {
            "lp_pdbbind": lp_metadata,
            "structure_source": {
                "mode": "pdbbind-v2020-r1",
                "metadata": structure_metadata,
            },
        },
    }
