"""Command-line interface."""

from __future__ import annotations

import argparse
import logging
import sys

from rdkit import RDLogger

from .builder import build_dataset, prepare_metadata, validate_inputs, validate_processed_dataset
from .config import load_config


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="lp-pdbbind-opt")
    sub = parser.add_subparsers(dest="command", required=True)

    for name in ("validate-inputs", "prepare-metadata", "build"):
        p = sub.add_parser(name)
        p.add_argument("--config", default="configs/default.yaml")
        if name == "build":
            p.add_argument("--overwrite", action="store_true")
            p.add_argument("--dry-run", action="store_true")
            p.add_argument("--limit", type=int, default=None)

    p_validate = sub.add_parser("validate-dataset")
    p_validate.add_argument("--processed-dir", default="data/processed/LP-PDBBind-Opt")

    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    RDLogger.DisableLog("rdApp.*")

    try:
        if args.command == "validate-inputs":
            cfg = load_config(args.config)
            validate_inputs(cfg)
        elif args.command == "prepare-metadata":
            cfg = load_config(args.config)
            prepare_metadata(cfg)
        elif args.command == "build":
            cfg = load_config(args.config)
            build_dataset(cfg, overwrite=args.overwrite, dry_run=args.dry_run, limit=args.limit)
        elif args.command == "validate-dataset":
            validate_processed_dataset(args.processed_dir)
    except Exception as exc:  # noqa: BLE001 - CLI should render any project error clearly.
        logging.error("%s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
