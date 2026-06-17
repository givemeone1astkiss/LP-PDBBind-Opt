#!/usr/bin/env bash
set -euo pipefail

PYTHONPATH=src python -m lp_pdbbind_opt.cli validate-inputs \
  --config configs/default.yaml

PYTHONPATH=src python -m lp_pdbbind_opt.cli build \
  --config configs/default.yaml \
  --overwrite

PYTHONPATH=src python -m lp_pdbbind_opt.cli validate-dataset \
  --processed-dir data/processed/LP-PDBBind-Opt
