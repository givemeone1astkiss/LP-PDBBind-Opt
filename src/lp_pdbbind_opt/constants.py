"""Shared constants for the strict LP-PDBBind-Opt builder."""

from __future__ import annotations

ALLOWED_SPLITS = {"train", "val", "test"}

ATOMIC_NUMBERS = {
    "H": 1,
    "B": 5,
    "C": 6,
    "N": 7,
    "O": 8,
    "F": 9,
    "P": 15,
    "S": 16,
    "Cl": 17,
    "Br": 35,
    "I": 53,
}

BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}
WATER_RESIDUES = {"HOH", "WAT", "H2O"}

DROP_REASONS = {
    "missing_structure_source",
    "missing_ligand_file",
    "missing_protein_file",
    "ligand_parse_failed",
    "ligand_sanitize_failed",
    "unsupported_ligand_element",
    "ligand_too_small",
    "ligand_too_large",
    "ligand_graph_disconnected",
    "covalent_complex",
    "clean_level_filter_failed",
    "not_protein_ligand_complex",
    "protein_parse_failed",
    "empty_pocket",
    "invalid_coordinates",
    "duplicate_complex",
    "ambiguous_structure_files",
    "unknown_error",
    "empty_split",
}
