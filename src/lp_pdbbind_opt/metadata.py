"""Metadata loading and PDBbind v2020.R1 layout scanning."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .constants import ALLOWED_SPLITS


@dataclass(frozen=True)
class LPEntry:
    pdb_id: str
    split: str
    clean: dict[str, bool]
    covalent: bool
    ligand_smiles: str
    affinity_type: str
    affinity_value: float | None
    raw: dict[str, str]


@dataclass(frozen=True)
class StructureEntry:
    pdb_id: str
    root: Path
    protein_file: Path | None
    ligand_file: Path | None
    ligand_sdf_file: Path | None
    ligand_mol2_file: Path | None
    pocket_file: Path | None
    ambiguous: bool = False


def parse_bool(value: str) -> bool:
    return value.strip().lower() in {"1", "true", "yes", "y", "t"}


def parse_float(value: str) -> float | None:
    try:
        if value.strip() == "":
            return None
        return float(value)
    except ValueError:
        return None


def normalize_split(value: str, split_mapping: dict[str, str]) -> str:
    key = value.strip().lower()
    return split_mapping.get(key, key)


def load_lp_entries(csv_path: Path, split_mapping: dict[str, str]) -> dict[str, LPEntry]:
    entries: dict[str, LPEntry] = {}
    with csv_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            return entries
        pdb_col = "pdbid" if "pdbid" in reader.fieldnames else reader.fieldnames[0]
        for row in reader:
            pdb_id = row.get(pdb_col, "").strip().lower()
            if not pdb_id:
                continue
            split = normalize_split(row.get("new_split", ""), split_mapping)
            clean = {level: parse_bool(row.get(level, "")) for level in ("CL1", "CL2", "CL3")}
            entries[pdb_id] = LPEntry(
                pdb_id=pdb_id,
                split=split,
                clean=clean,
                covalent=parse_bool(row.get("covalent", "")),
                ligand_smiles=row.get("smiles", "") or row.get("ligand_smiles", ""),
                affinity_type=row.get("kd/ki", ""),
                affinity_value=parse_float(row.get("value", "")),
                raw=dict(row),
            )
    return entries


def _single_match(root: Path, patterns: list[str]) -> tuple[Path | None, bool]:
    matches: list[Path] = []
    for pattern in patterns:
        matches.extend(root.glob(pattern))
    matches = sorted({m for m in matches if m.is_file()})
    return (matches[0] if matches else None, len(matches) > 1)


def scan_pdbbind_r1_structures(structure_dir: Path) -> dict[str, StructureEntry]:
    pl_root = structure_dir / "P-L"
    if not pl_root.exists():
        candidates = list(structure_dir.glob("**/P-L"))
        if candidates:
            pl_root = candidates[0]

    entries: dict[str, StructureEntry] = {}
    if not pl_root.exists():
        return entries

    for year_dir in sorted(p for p in pl_root.iterdir() if p.is_dir()):
        for pdb_dir in sorted(p for p in year_dir.iterdir() if p.is_dir()):
            pdb_id = pdb_dir.name.lower()
            exact_protein = pdb_dir / f"{pdb_id}_protein.pdb"
            exact_sdf = pdb_dir / f"{pdb_id}_ligand.sdf"
            exact_mol2 = pdb_dir / f"{pdb_id}_ligand.mol2"
            exact_pocket = pdb_dir / f"{pdb_id}_pocket.pdb"

            protein, amb_protein = (
                (exact_protein, False)
                if exact_protein.exists()
                else _single_match(pdb_dir, ["*protein*.pdb", "*receptor*.pdb"])
            )
            sdf = exact_sdf if exact_sdf.exists() else _single_match(pdb_dir, ["*ligand*.sdf"])[0]
            mol2 = exact_mol2 if exact_mol2.exists() else _single_match(pdb_dir, ["*ligand*.mol2"])[0]
            pocket = exact_pocket if exact_pocket.exists() else _single_match(pdb_dir, ["*pocket*.pdb"])[0]
            ligand = sdf or mol2 or _single_match(pdb_dir, ["*ligand*.pdb"])[0]

            if pdb_id in entries:
                previous = entries[pdb_id]
                entries[pdb_id] = StructureEntry(
                    pdb_id=pdb_id,
                    root=previous.root,
                    protein_file=previous.protein_file,
                    ligand_file=previous.ligand_file,
                    ligand_sdf_file=previous.ligand_sdf_file,
                    ligand_mol2_file=previous.ligand_mol2_file,
                    pocket_file=previous.pocket_file,
                    ambiguous=True,
                )
                continue

            entries[pdb_id] = StructureEntry(
                pdb_id=pdb_id,
                root=pdb_dir,
                protein_file=protein,
                ligand_file=ligand,
                ligand_sdf_file=sdf,
                ligand_mol2_file=mol2,
                pocket_file=pocket,
                ambiguous=amb_protein,
            )
    return entries


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def split_counts(entries: dict[str, LPEntry], ids: set[str] | None = None) -> dict[str, int]:
    counts = {split: 0 for split in sorted(ALLOWED_SPLITS)}
    selected = ids if ids is not None else set(entries)
    for pdb_id in selected:
        entry = entries.get(pdb_id)
        if entry and entry.split in counts:
            counts[entry.split] += 1
    return counts
