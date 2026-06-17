"""Strict LP-PDBBind-Opt build orchestration."""

from __future__ import annotations

import json
import logging
import pickle
import platform
import shutil
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import lmdb
import numpy as np
import yaml
from rdkit import rdBase

from .checksum import sha256_file
from .config import BuildConfig
from .constants import ALLOWED_SPLITS
from .errors import InputValidationError
from .metadata import (
    LPEntry,
    StructureEntry,
    load_lp_entries,
    scan_pdbbind_r1_structures,
    split_counts,
    write_csv,
)
from .structures import (
    centered_sample,
    extract_residue_pocket,
    parse_ligand,
    parse_protein_pdb,
)

LOGGER = logging.getLogger(__name__)


def validate_inputs(cfg: BuildConfig) -> None:
    missing: list[str] = []
    if not cfg.lp_csv.exists():
        missing.append(str(cfg.lp_csv))
    if not cfg.index_dir.exists():
        missing.append(str(cfg.index_dir))
    if not cfg.structure_dir.exists():
        missing.append(str(cfg.structure_dir))
    if not list(cfg.index_dir.glob("INDEX_general_PL*.lst")):
        missing.append(f"{cfg.index_dir}/INDEX_general_PL*.lst")
    if not (cfg.structure_dir / "P-L").exists() and not list(cfg.structure_dir.glob("**/P-L")):
        missing.append(f"{cfg.structure_dir}/P-L")
    if missing:
        msg = "\n".join(f"Required input missing: {item}" for item in missing)
        raise InputValidationError(
            f"{msg}\nThis project does not download PDBbind-derived data."
        )
    cfg.output_dir.parent.mkdir(parents=True, exist_ok=True)
    cfg.intermediate_dir.parent.mkdir(parents=True, exist_ok=True)
    LOGGER.info("Input validation passed")


def _load_all(cfg: BuildConfig) -> tuple[dict[str, LPEntry], dict[str, StructureEntry]]:
    split_mapping = cfg.raw.get("metadata", {}).get("split_mapping", {})
    lp_entries = load_lp_entries(cfg.lp_csv, split_mapping)
    structure_entries = scan_pdbbind_r1_structures(cfg.structure_dir)
    return lp_entries, structure_entries


def prepare_metadata(cfg: BuildConfig) -> dict[str, Any]:
    validate_inputs(cfg)
    lp_entries, structure_entries = _load_all(cfg)
    intersection = set(lp_entries) & set(structure_entries)
    missing_in_source = set(lp_entries) - set(structure_entries)
    missing_in_lp = set(structure_entries) - set(lp_entries)

    meta_dir = cfg.intermediate_dir / "metadata"
    write_csv(
        meta_dir / "lp_pdbbind_normalized.csv",
        [
            {
                "pdb_id": e.pdb_id,
                "split": e.split,
                "CL1": e.clean.get("CL1", False),
                "CL2": e.clean.get("CL2", False),
                "CL3": e.clean.get("CL3", False),
                "covalent": e.covalent,
                "ligand_smiles": e.ligand_smiles,
                "affinity_type": e.affinity_type,
                "affinity": e.affinity_value,
            }
            for e in sorted(lp_entries.values(), key=lambda row: row.pdb_id)
        ],
        [
            "pdb_id",
            "split",
            "CL1",
            "CL2",
            "CL3",
            "covalent",
            "ligand_smiles",
            "affinity_type",
            "affinity",
        ],
    )
    write_csv(
        meta_dir / "pdbbind_r1_normalized.csv",
        [
            {
                "pdb_id": e.pdb_id,
                "root": str(e.root),
                "protein_file": str(e.protein_file or ""),
                "ligand_file": str(e.ligand_file or ""),
                "ligand_sdf_file": str(e.ligand_sdf_file or ""),
                "ligand_mol2_file": str(e.ligand_mol2_file or ""),
                "pocket_file": str(e.pocket_file or ""),
                "ambiguous": e.ambiguous,
            }
            for e in sorted(structure_entries.values(), key=lambda row: row.pdb_id)
        ],
        [
            "pdb_id",
            "root",
            "protein_file",
            "ligand_file",
            "ligand_sdf_file",
            "ligand_mol2_file",
            "pocket_file",
            "ambiguous",
        ],
    )
    write_csv(
        meta_dir / "intersection.csv",
        [
            {
                "pdb_id": pdb_id,
                "split": lp_entries[pdb_id].split,
                "protein_file": str(structure_entries[pdb_id].protein_file or ""),
                "ligand_file": str(structure_entries[pdb_id].ligand_file or ""),
            }
            for pdb_id in sorted(intersection)
        ],
        ["pdb_id", "split", "protein_file", "ligand_file"],
    )
    stats = {
        "n_lp_pdbbind_total": len(lp_entries),
        "n_structure_source_total": len(structure_entries),
        "n_intersection_total": len(intersection),
        "n_intersection_by_split": split_counts(lp_entries, intersection),
        "n_missing_in_structure_source_by_split": split_counts(lp_entries, missing_in_source),
        "n_missing_in_lp_pdbbind": len(missing_in_lp),
        "note": (
            "PDBbind v2020.R1 is a reprocessed structure source and may not match the "
            "complete older PDBbind v2020 universe used by LP-PDBBind."
        ),
    }
    (meta_dir / "metadata_statistics.json").write_text(
        json.dumps(stats, indent=2, sort_keys=True), encoding="utf-8"
    )
    LOGGER.info(
        "Prepared metadata: LP=%d, structures=%d, intersection=%d",
        len(lp_entries),
        len(structure_entries),
        len(intersection),
    )
    return stats


def _drop_row(entry: LPEntry, reason: str, detail: str = "") -> dict[str, Any]:
    return {
        "pdb_id": entry.pdb_id,
        "split": entry.split,
        "drop_reason": reason,
        "detail": detail,
    }


def _reason_from_exception(exc: Exception) -> str:
    text = str(exc)
    for reason in (
        "ligand_sanitize_failed",
        "ligand_graph_disconnected",
        "unsupported_ligand_element",
        "ligand_too_small",
        "ligand_too_large",
        "protein_parse_failed",
        "empty_pocket",
        "invalid_coordinates",
        "ligand_parse_failed",
    ):
        if reason in text:
            return reason
    return "unknown_error"


def _index_row(
    *,
    entry: LPEntry,
    structure: StructureEntry,
    ligand: Any,
    pocket: Any,
    center: np.ndarray,
) -> dict[str, Any]:
    residue_count = len(set(pocket.residue_key))
    return {
        "sample_id": entry.pdb_id,
        "pdb_id": entry.pdb_id,
        "split": entry.split,
        "structure_source_mode": "pdbbind-v2020-r1",
        "clean_level": "CL1",
        "covalent": entry.covalent,
        "ligand_smiles": ligand.smiles,
        "n_ligand_atoms": int(ligand.pos.shape[0]),
        "n_ligand_heavy_atoms": int(ligand.n_heavy_atoms),
        "n_ligand_bonds": int(ligand.bond_index.shape[1] // 2),
        "n_pocket_atoms": int(pocket.pos.shape[0]),
        "n_pocket_residues": int(residue_count),
        "affinity": entry.affinity_value,
        "center_x": float(center[0]),
        "center_y": float(center[1]),
        "center_z": float(center[2]),
        "source_ligand_file": str(structure.ligand_file or ""),
        "source_protein_file": str(structure.protein_file or ""),
        "drop_reason": "",
    }


def _write_lmdb_samples(samples_by_split: dict[str, list[dict[str, Any]]], output_dir: Path, map_size: int) -> None:
    for split in ("train", "val", "test"):
        env = lmdb.open(str(output_dir / f"{split}.lmdb"), map_size=map_size, subdir=False)
        try:
            with env.begin(write=True) as txn:
                for sample in samples_by_split.get(split, []):
                    txn.put(sample["id"].encode("utf-8"), pickle.dumps(sample, protocol=pickle.HIGHEST_PROTOCOL))
                txn.put(b"__len__", str(len(samples_by_split.get(split, []))).encode("ascii"))
        finally:
            env.sync()
            env.close()


def _output_exists(output_dir: Path) -> bool:
    return output_dir.exists() and any(output_dir.iterdir())


def build_dataset(
    cfg: BuildConfig,
    *,
    overwrite: bool = False,
    dry_run: bool = False,
    limit: int | None = None,
) -> None:
    validate_inputs(cfg)
    effective_overwrite = overwrite or cfg.overwrite
    if dry_run:
        LOGGER.info("Dry run enabled; no processed dataset will be written")
    elif _output_exists(cfg.output_dir):
        if not effective_overwrite:
            raise InputValidationError(
                f"Output directory already exists and is not empty: {cfg.output_dir}. "
                "Use --overwrite to replace generated outputs."
            )
        shutil.rmtree(cfg.output_dir)
    if not dry_run and effective_overwrite and cfg.intermediate_dir.exists():
        shutil.rmtree(cfg.intermediate_dir)

    prepare_metadata(cfg)
    lp_entries, structure_entries = _load_all(cfg)

    filters = cfg.raw["filters"]
    ligand_cfg = cfg.raw["ligand"]
    protein_cfg = cfg.raw["protein"]
    allowed_elements = set(filters["allowed_ligand_elements"])
    samples_by_split: dict[str, list[dict[str, Any]]] = {split: [] for split in ALLOWED_SPLITS}
    index_rows: list[dict[str, Any]] = []
    dropped_rows: list[dict[str, Any]] = []
    element_distribution: Counter[str] = Counter()
    bond_type_distribution: Counter[str] = Counter()
    ligand_atom_counts: list[int] = []
    pocket_atom_counts: list[int] = []

    processed_candidates = 0
    for entry in sorted(lp_entries.values(), key=lambda row: row.pdb_id):
        if entry.split not in ALLOWED_SPLITS:
            dropped_rows.append(_drop_row(entry, "empty_split", "new_split is empty or unsupported"))
            continue
        structure = structure_entries.get(entry.pdb_id)
        if structure is None:
            dropped_rows.append(_drop_row(entry, "missing_structure_source"))
            continue
        if structure.ambiguous:
            dropped_rows.append(_drop_row(entry, "ambiguous_structure_files"))
            continue
        if not entry.clean.get(cfg.clean_level, False):
            dropped_rows.append(_drop_row(entry, "clean_level_filter_failed"))
            continue
        if entry.covalent and not filters.get("allow_covalent", False):
            dropped_rows.append(_drop_row(entry, "covalent_complex"))
            continue
        if structure.protein_file is None:
            dropped_rows.append(_drop_row(entry, "missing_protein_file"))
            continue
        if structure.ligand_file is None:
            dropped_rows.append(_drop_row(entry, "missing_ligand_file"))
            continue

        if limit is not None and processed_candidates >= limit:
            break
        processed_candidates += 1

        try:
            ligand = parse_ligand(
                structure.ligand_file,
                sanitize=bool(ligand_cfg.get("sanitize", True)),
                include_hydrogens=bool(ligand_cfg.get("include_hydrogens", False)),
                allowed_elements=allowed_elements,
                min_heavy_atoms=int(filters["min_ligand_heavy_atoms"]),
                max_heavy_atoms=int(filters["max_ligand_heavy_atoms"]),
                require_connected=bool(filters["require_connected_ligand_graph"]),
            )
            protein = parse_protein_pdb(
                structure.protein_file,
                keep_water=bool(protein_cfg.get("keep_water", False)),
                keep_hetero_atoms=bool(protein_cfg.get("keep_hetero_atoms", False)),
            )
            pocket = extract_residue_pocket(protein, ligand.pos[ligand.element > 1], cfg.radius)
            sample = centered_sample(
                pdb_id=entry.pdb_id,
                split=entry.split,
                ligand=ligand,
                pocket=pocket,
                affinity=entry.affinity_value,
                lp_metadata={
                    "category": entry.raw.get("category", ""),
                    "resolution": entry.raw.get("resolution", ""),
                    "date": entry.raw.get("date", ""),
                    "affinity_type": entry.affinity_type,
                },
                structure_metadata={
                    "root": str(structure.root),
                    "protein_file": str(structure.protein_file),
                    "ligand_file": str(structure.ligand_file),
                    "pocket_file": str(structure.pocket_file or ""),
                },
            )
        except Exception as exc:  # noqa: BLE001 - per-sample failures are recorded.
            dropped_rows.append(_drop_row(entry, _reason_from_exception(exc), str(exc)))
            continue

        samples_by_split[entry.split].append(sample)
        index_rows.append(
            _index_row(
                entry=entry,
                structure=structure,
                ligand=ligand,
                pocket=pocket,
                center=ligand.center,
            )
        )
        element_distribution.update(ligand.element_symbols)
        bond_type_distribution.update(map(str, ligand.bond_type.tolist()))
        ligand_atom_counts.append(int(ligand.n_heavy_atoms))
        pocket_atom_counts.append(int(pocket.pos.shape[0]))

        if processed_candidates % 1000 == 0:
            LOGGER.info("Processed %d strict candidates; retained=%d", processed_candidates, len(index_rows))

    if dry_run:
        LOGGER.info("Dry run processed=%d retained=%d dropped=%d", processed_candidates, len(index_rows), len(dropped_rows))
        return

    cfg.output_dir.mkdir(parents=True, exist_ok=True)
    reports_dir = cfg.output_dir / "reports"
    reports_dir.mkdir(parents=True, exist_ok=True)
    _write_lmdb_samples(samples_by_split, cfg.output_dir, cfg.map_size)

    index_fields = [
        "sample_id",
        "pdb_id",
        "split",
        "structure_source_mode",
        "clean_level",
        "covalent",
        "ligand_smiles",
        "n_ligand_atoms",
        "n_ligand_heavy_atoms",
        "n_ligand_bonds",
        "n_pocket_atoms",
        "n_pocket_residues",
        "affinity",
        "center_x",
        "center_y",
        "center_z",
        "source_ligand_file",
        "source_protein_file",
        "drop_reason",
    ]
    write_csv(cfg.output_dir / "index.csv", index_rows, index_fields)
    write_csv(cfg.output_dir / "dropped_entries.csv", dropped_rows, ["pdb_id", "split", "drop_reason", "detail"])

    drop_counts = Counter(row["drop_reason"] for row in dropped_rows)
    n_samples = {split: len(samples_by_split[split]) for split in ("train", "val", "test")}
    stats = {
        "dataset_name": "LP-PDBBind-Opt",
        "dataset_version": str(cfg.raw["project"]["version"]),
        "structure_source_mode": cfg.structure_source_mode,
        "benchmark": "strict",
        "n_total": sum(n_samples.values()),
        "n_train": n_samples["train"],
        "n_val": n_samples["val"],
        "n_test": n_samples["test"],
        "n_lp_pdbbind_ids": len(lp_entries),
        "n_structure_source_ids": len(structure_entries),
        "n_intersection_ids": len(set(lp_entries) & set(structure_entries)),
        "filters": filters,
        "element_distribution": dict(sorted(element_distribution.items())),
        "bond_type_distribution": dict(sorted(bond_type_distribution.items())),
        "ligand_atom_count_distribution": _distribution(ligand_atom_counts),
        "pocket_atom_count_distribution": _distribution(pocket_atom_counts),
        "dropped_entry_counts": dict(sorted(drop_counts.items())),
    }
    (cfg.output_dir / "statistics.json").write_text(
        json.dumps(stats, indent=2, sort_keys=True), encoding="utf-8"
    )
    _write_manifest(cfg, n_samples)
    (cfg.output_dir / "preprocessing_config.yaml").write_text(
        yaml.safe_dump(cfg.raw, sort_keys=False), encoding="utf-8"
    )
    _write_reports(cfg.output_dir, stats, drop_counts)
    LOGGER.info("Build complete: %s", cfg.output_dir)


def _distribution(values: list[int]) -> dict[str, Any]:
    if not values:
        return {}
    array = np.asarray(values)
    return {
        "min": int(array.min()),
        "max": int(array.max()),
        "mean": float(array.mean()),
        "median": float(np.median(array)),
        "p05": float(np.percentile(array, 5)),
        "p95": float(np.percentile(array, 95)),
    }


def _write_manifest(cfg: BuildConfig, n_samples: dict[str, int]) -> None:
    input_files = [cfg.lp_csv, *sorted(cfg.index_dir.glob("*"))]
    archive_dir = cfg.index_dir.parent / "archives"
    if archive_dir.exists():
        input_files.extend(sorted(archive_dir.glob("*")))
    manifest = {
        "project": "LP-PDBBind-Opt",
        "dataset_version": str(cfg.raw["project"]["version"]),
        "created_at": datetime.now(timezone.utc).isoformat(),
        "git_commit": "",
        "python_version": platform.python_version(),
        "rdkit_version": rdBase.rdkitVersion,
        "structure_source_mode": cfg.structure_source_mode,
        "input_files": [
            {"path": str(path), "sha256": sha256_file(path)}
            for path in input_files
            if path.is_file()
        ],
        "config_sha256": sha256_file(cfg.config_path),
        "n_samples": n_samples,
    }
    (cfg.output_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8"
    )


def _write_reports(output_dir: Path, stats: dict[str, Any], drop_counts: Counter[str]) -> None:
    reports_dir = output_dir / "reports"
    split_md = [
        "# Split Statistics",
        "",
        f"- train: {stats['n_train']}",
        f"- val: {stats['n_val']}",
        f"- test: {stats['n_test']}",
        f"- total: {stats['n_total']}",
        "",
        "The split is inherited from LP-PDBBind `new_split` for retained IDs.",
    ]
    (reports_dir / "split_statistics.md").write_text("\n".join(split_md) + "\n", encoding="utf-8")

    filtering_md = ["# Filtering Report", ""]
    for reason, count in sorted(drop_counts.items()):
        filtering_md.append(f"- {reason}: {count}")
    (reports_dir / "filtering_report.md").write_text(
        "\n".join(filtering_md) + "\n", encoding="utf-8"
    )

    leakage_md = [
        "# Leakage Sanity Report",
        "",
        "This builder does not create a new split. It preserves LP-PDBBind `new_split` exactly.",
        "No entry outside the LP-PDBBind and PDBbind v2020.R1 intersection is retained.",
    ]
    (reports_dir / "leakage_sanity_report.md").write_text(
        "\n".join(leakage_md) + "\n", encoding="utf-8"
    )


def validate_processed_dataset(processed_dir: str | Path) -> None:
    root = Path(processed_dir)
    required = [
        root / "train.lmdb",
        root / "val.lmdb",
        root / "test.lmdb",
        root / "index.csv",
        root / "dropped_entries.csv",
        root / "statistics.json",
        root / "manifest.json",
        root / "preprocessing_config.yaml",
    ]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise InputValidationError("Processed dataset is incomplete: " + ", ".join(missing))

    stats = json.loads((root / "statistics.json").read_text(encoding="utf-8"))
    counts: dict[str, int] = {}
    for split in ("train", "val", "test"):
        env = lmdb.open(str(root / f"{split}.lmdb"), readonly=True, lock=False, subdir=False)
        try:
            with env.begin() as txn:
                raw = txn.get(b"__len__")
                counts[split] = int(raw.decode("ascii")) if raw else 0
        finally:
            env.close()
    expected = {"train": stats["n_train"], "val": stats["n_val"], "test": stats["n_test"]}
    if counts != expected:
        raise InputValidationError(f"LMDB counts do not match statistics: {counts} != {expected}")
    LOGGER.info("Processed dataset validation passed: %s", root)


def summarize_lmdb_counts(processed_dir: Path) -> dict[str, int]:
    counts: dict[str, int] = defaultdict(int)
    for split in ("train", "val", "test"):
        env = lmdb.open(str(processed_dir / f"{split}.lmdb"), readonly=True, lock=False, subdir=False)
        try:
            with env.begin() as txn:
                raw = txn.get(b"__len__")
                counts[split] = int(raw.decode("ascii")) if raw else 0
        finally:
            env.close()
    return dict(counts)
