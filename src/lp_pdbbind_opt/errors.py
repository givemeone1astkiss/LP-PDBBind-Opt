"""Project-specific exceptions."""

from __future__ import annotations


class LPPDBBindOptError(Exception):
    """Base project error."""


class InputValidationError(LPPDBBindOptError):
    """Raised when required local files are missing or invalid."""


class StructureParseError(LPPDBBindOptError):
    """Raised when a structure cannot be parsed."""


class LigandGraphError(LPPDBBindOptError):
    """Raised when a ligand graph is invalid."""


class PocketExtractionError(LPPDBBindOptError):
    """Raised when pocket extraction fails."""
