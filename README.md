# CSD-Based Screening for Electropolymerizable Organic Electrode Crystals

This repository contains the Python workflow used to mine the Cambridge Structural Database (CSD) for organic crystal building blocks containing electropolymerizable and redox-active motifs (exemplified by Ac/DMAC and carbazole scaffolds), quantify intermolecular polymerization-site geometry, and annotate molecular formula, metal content, and topological symmetry.

## Workflow Overview

1. **`01_csd_site_screening.py`**
   - Queries the local CSD installation via the CCDC Python API using SMARTS templates with `[c:1]` atom tags marking candidate electropolymerization sites (`DMAC` and `CZ`; optional `DPA`).
   - Reduces each hit crystal to `P1` symmetry and constructs a `2x2x2` supercell (`((0,0,0), (2,2,2))`, `AnyAtomIncluded`).
   - Computes intermolecular `[c:1]`–`[c:1]` distances (`dist`), least-squares aromatic-ring plane normal angles (`angle`, 0–90°), and bidirectional point-to-plane projection distances (`proj1`, `proj2`).
   - Counts valid site pairs satisfying `dist <= 5.0 Å` and `angle <= 45.0°`, together with P1 cell volume, pair density (`n / nm³`), and matched fragments per molecule (`matched_frag_per_mol`; each scaffold contributes two `[c:1]` sites).
   - Skips entries with known packing/disorder failures or supercells exceeding `1,000` molecular components.

2. **`02_topology_metal_annotation.py`**
   - Reads the Excel tables produced by Step 1 (`DMAC_measure.xlsx`, `CZ_measure.xlsx`, etc.).
   - Annotates molecular formulas, deduplicated metal element lists (`has_metal`, `metal`), and bridgehead topological equivalence classes (`topo_eq_group`, `sym_flag`: `unsubstituted`, `mono`, `sym`, or `asym`) using RDKit `CanonicalRankAtoms`.
   - Preserves a strict 1-row-per-crystal mapping via left-join on `id` (with optional `--expand-components` for multi-component crystals).

## Requirements

- Licensed **Cambridge Structural Database (CSD)** installation and **CCDC Python API** (`ccdc`)
- Python 3.9+ with packages listed in `requirements.txt` (`numpy`, `pandas`, `openpyxl`, `xlsxwriter`, `rdkit`)

## Usage

Run within the Python environment where `ccdc` is installed:

```bash
# Step 1: Mine CSD and measure intermolecular polymerization-site geometry
python 01_csd_site_screening.py --scaffolds DMAC CZ --output-dir ./results

# Step 2: Annotate formula, metal content, and topological symmetry
python 02_topology_metal_annotation.py --preset DMAC --input ./results/DMAC_measure.xlsx --output ./results/DMAC_annotated.xlsx
python 02_topology_metal_annotation.py --preset CZ --input ./results/CZ_measure.xlsx --output ./results/CZ_annotated.xlsx
```

Use `--limit 10` on either script to perform a quick smoke test before full screening.

## Data Availability & CCDC Compliance

In accordance with CCDC redistribution policies, raw CSD `.cif` files are not redistributed in this repository. Readers with a CSD license can reproduce all screening stages using the scripts above and the CSD Refcode tables provided in the manuscript Supporting Information. Optimized polymerized structures for the final selected candidates (`L-Px-Cz`, `L-C4H8-Cz`, `L-C5H10-Cz`, `L-Dpa-Ac`) are provided separately in the Supporting Information / Zenodo archive.
