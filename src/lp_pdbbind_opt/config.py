"""Configuration loading."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml


@dataclass(frozen=True)
class BuildConfig:
    raw: dict[str, Any]
    config_path: Path

    @property
    def lp_csv(self) -> Path:
        return Path(self.raw["paths"]["lp_pdbbind_csv"])

    @property
    def index_dir(self) -> Path:
        return Path(self.raw["paths"]["pdbbind_r1_index_dir"])

    @property
    def structure_dir(self) -> Path:
        return Path(self.raw["paths"]["pdbbind_r1_structure_dir"])

    @property
    def output_dir(self) -> Path:
        return Path(self.raw["paths"]["output_dir"])

    @property
    def intermediate_dir(self) -> Path:
        return Path(self.raw["paths"]["intermediate_dir"])

    @property
    def structure_source_mode(self) -> str:
        return str(self.raw["structure_source"]["mode"])

    @property
    def clean_level(self) -> str:
        return str(self.raw["filters"]["clean_level"])

    @property
    def radius(self) -> float:
        return float(self.raw["pocket"]["radius_angstrom"])

    @property
    def overwrite(self) -> bool:
        return bool(self.raw.get("runtime", {}).get("overwrite", False))

    @property
    def map_size(self) -> int:
        gb = int(self.raw.get("export", {}).get("map_size_gb", 64))
        return gb * 1024**3


def load_config(path: str | Path) -> BuildConfig:
    config_path = Path(path)
    with config_path.open("r", encoding="utf-8") as handle:
        raw = yaml.safe_load(handle)
    if not isinstance(raw, dict):
        raise ValueError(f"Config is not a mapping: {config_path}")
    return BuildConfig(raw=raw, config_path=config_path)
