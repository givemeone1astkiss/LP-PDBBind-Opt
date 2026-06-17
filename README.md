# LP-PDBBind-Opt

LP-PDBBind-Opt is a strict, reproducible benchmark builder for pocket-conditioned
structure-based drug design on PDBbind-derived protein-ligand complexes.

This repository contains the code and protocol only. It does not publish PDBbind
structures, rebuilt structures, LMDB files, or any other PDBbind-derived dataset artifact.
The constructed dataset is intended to be released separately under the applicable data
license terms.

## Benchmark Definition

The benchmark is the strict LP-PDBBind-Opt dataset:

```text
LP-PDBBind split metadata
+ local PDBbind v2020.R1 protein-ligand structures
+ CL1
+ non-covalent complexes
+ valid small-molecule ligand graph
+ valid ligand-centered 10 A protein pocket
```

The split is inherited directly from LP-PDBBind `new_split`. The builder never creates a
new train/validation/test split and never includes entries outside the intersection of
LP-PDBBind and the local PDBbind v2020.R1 protein-ligand structure source.

## Data Sources

Required local inputs:

```text
data/raw/lp_pdbbind/LP_PDBBind.csv
data/raw/pdbbind_v2020_r1/index/
data/raw/pdbbind_v2020_r1/structures/
```

`LP_PDBBind.csv` comes from the LP-PDBBind project:

```text
THGLab/LP-PDBBind
https://github.com/THGLab/LP-PDBBind
```

PDBbind v2020.R1 index files and protein-ligand complex structures must be obtained
manually by the user from PDBbind+ according to the PDBbind license. This code does not
download, authenticate to, mirror, or redistribute PDBbind files.

Download the following two PDBbind v2020.R1 packages from PDBbind+:

```text
https://www.pdbbind-plus.org.cn/download

PDBbind v2020.R1 -> Index files
PDBbind v2020.R1 -> Protein-ligand complex structures
```

Place or extract them into the following layout:

```text
data/raw/pdbbind_v2020_r1/
+-- index/
|   +-- INDEX_general_NL.2020R1.lst
|   +-- INDEX_general_PL.2020R1.lst
|   +-- INDEX_general_PN.2020R1.lst
|   +-- INDEX_general_PP.2020R1.lst
|   +-- README
+-- structures/
    +-- P-L/
        +-- 1981-2000/
        +-- 2001-2010/
        +-- 2011-2019/
```

If keeping the downloaded archives for local provenance, put them under:

```text
data/raw/pdbbind_v2020_r1/archives/
```

The archives directory is optional and is not used by the builder after extraction.

The local `external/LP-PDBBind` and `external/HiQBind` directories, if present during
development, are reference clones only. They are not part of the published repository. The
strict default build does not call HiQBind code.


## Installation

Use Python 3.10 or newer with RDKit, NumPy, PyYAML, and LMDB available.

```bash
pip install -e .
```

If running directly from a checkout without installation:

```bash
export PYTHONPATH=src
```

## Build

After preparing `LP_PDBBind.csv` and extracting the PDBbind v2020.R1 packages into the
directories shown above, run:

```bash
PYTHONPATH=src python -m lp_pdbbind_opt.cli validate-inputs \
  --config configs/default.yaml

PYTHONPATH=src python -m lp_pdbbind_opt.cli build \
  --config configs/default.yaml \
  --overwrite

PYTHONPATH=src python -m lp_pdbbind_opt.cli validate-dataset \
  --processed-dir data/processed/LP-PDBBind-Opt
```

The convenience script runs the same sequence:

```bash
bash scripts/build_benchmark.sh
```

## Output

The processed dataset is written to:

```text
data/processed/LP-PDBBind-Opt/
```

Expected files:

```text
train.lmdb
val.lmdb
test.lmdb
index.csv
dropped_entries.csv
statistics.json
manifest.json
preprocessing_config.yaml
reports/split_statistics.md
reports/filtering_report.md
reports/leakage_sanity_report.md
README.md
```

Each LMDB sample stores protein pocket features, ligand graph features, centered
coordinates, affinity metadata, and source metadata. Coordinates are in Angstrom and are
centered by the ligand heavy-atom centroid.

## Current Local Build

The local build produced by this protocol contains:

```text
total: 13305
train: 7240
val:   1869
test:  4196
```

Dropped entries were recorded in `dropped_entries.csv`; the local run reported:

```text
clean_level_filter_failed: 4825
covalent_complex: 268
empty_split: 648
missing_structure_source: 396
unsupported_ligand_element: 1
```

These generated data files are not intended to be committed to GitHub.

## Schema Summary

Each serialized sample contains:

```text
id, pdb_id, split
protein_pos, protein_element, protein_atom_name, protein_residue_name,
protein_residue_id, protein_chain_id, protein_is_backbone
ligand_pos, ligand_element, ligand_formal_charge, ligand_aromatic,
ligand_bond_index, ligand_bond_type, ligand_smiles
center, affinity, source
```

`index.csv` provides per-sample counts, source file paths, centroid coordinates, split,
and benchmark metadata. `manifest.json` records software versions and checksums for the
configuration and small metadata inputs.

## Related Projects And Citation

This builder combines the LP-PDBBind split metadata with local PDBbind v2020.R1
protein-ligand structures and follows the release boundary used by upstream PDBbind-Opt
workflows.

Related repositories:

```text
LP-PDBBind:
https://github.com/THGLab/LP-PDBBind

HiQBind / PDBBind-Opt workflow:
https://github.com/THGLab/HiQBind
```

The HiQBind README requests citation of:

```text
Yingze Wang, Kunyang Sun, Jie Li, Xingyi Guan, Oufan Zhang, Dorian Bagni,
Yang Zhang, Heather A. Carlson, and Teresa Head-Gordon. "A workflow to create
a high-quality protein-ligand binding dataset for training, validation, and
prediction tasks." Digital Discovery (2025). DOI: 10.1039/D4DD00357H.
```

If using this builder or a dataset produced with it, cite the relevant upstream projects,
PDBbind/PDBbind+, and any publication associated with the model or benchmark in which the
processed dataset is used.


## License And Release Policy

The repository may publish source code, configuration, documentation, schemas, reports,
and synthetic test fixtures. It must not publish:

```text
PDBbind structures
PDBbind v2020.R1 archives
PDBbind-derived LMDB files
rebuilt PDBBind-Opt-compatible structures
large derivative structure archives
external reference repository clones
```

Users are responsible for obtaining PDBbind v2020.R1 and LP-PDBBind metadata under the
terms of the upstream projects and data providers.
