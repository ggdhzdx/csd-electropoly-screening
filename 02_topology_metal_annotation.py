#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 2: Molecular Formula, Metal-Content, and Topological Symmetry Annotation.

Reads the screening Excel tables produced by `01_csd_site_screening.py`, queries each
CSD crystal structure, detects metal atoms (deduplicated), identifies bridgehead atoms
connecting each matched redox/electropolymerizable scaffold to the host molecule, and
classifies topological symmetry using RDKit canonical atom ranks (`CanonicalRankAtoms`).
"""

import argparse
import os
from collections import Counter
from typing import Dict, List, Optional, Tuple

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font
from rdkit import Chem


PRESETS: Dict[str, Dict[str, str]] = {
    "DMAC": {
        "input": "DMAC_measure.xlsx",
        "output": "DMAC_annotated.xlsx",
        "smarts": "[H]c1c([H])[c:1]([H])c([H])c2c1[N]c3c([H])c([H])[c:1]([H])c([H])c3C2(C([H])([H])[H])C([H])([H])[H]",
    },
    "CZ": {
        "input": "CZ_measure.xlsx",
        "output": "CZ_annotated.xlsx",
        "smarts": "[H]c1c2c(c3c([N]2)c([H])c([H])[c:1]([H])c3[H])c([H])[c:1]([H])c1[H]",
    },
    "DPA": {
        "input": "DPA_measure.xlsx",
        "output": "DPA_annotated.xlsx",
        "smarts": "[H]c1c([N]c2c([H])c([H])[c:1]([H])c([H])c2[H])c([H])c([H])[c:1]([H])c1[H]",
    },
}


def ccdc_to_rdkit(ccdc_mol) -> Optional[Chem.Mol]:
    """
    Convert a CCDC Molecule to an RDKit Mol while preserving atom index ordering.
    Falls back to lenient valence/ring perception for organometallic or hypervalent
    complexes so `CanonicalRankAtoms` remains safe across RDKit versions.
    """
    if ccdc_mol is None:
        return None

    molblock = ccdc_mol.to_string("sdf")
    if not molblock:
        return None

    rdkit_m = Chem.MolFromMolBlock(molblock, sanitize=False, removeHs=False)
    if rdkit_m is None:
        return None

    try:
        Chem.SanitizeMol(rdkit_m)
    except Exception:
        rdkit_m = Chem.MolFromMolBlock(molblock, sanitize=False, removeHs=False)
        if rdkit_m is None:
            return None
        rdkit_m.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(rdkit_m)
        try:
            Chem.SetAromaticity(rdkit_m)
        except Exception:
            pass

    if rdkit_m.GetNumAtoms() != len(ccdc_mol.atoms):
        raise ValueError(
            f"Atom count mismatch: RDKit ({rdkit_m.GetNumAtoms()}) != CCDC ({len(ccdc_mol.atoms)})"
        )

    return rdkit_m


def find_metal(ccdc_mol) -> Tuple[bool, str]:
    """
    Detect metal atoms in a CCDC Molecule.

    Returns:
        (has_metal, metal_symbols)
        - has_metal: bool indicating presence of any metal atom.
        - metal_symbols: sorted, deduplicated '.'-joined element symbols ('' if none;
          avoids literal 'None' which pandas parses as NaN).
    """
    if ccdc_mol is None:
        return False, ""

    metal_symbols = sorted({atom.atomic_symbol for atom in ccdc_mol.atoms if atom.is_metal})
    if metal_symbols:
        return True, ".".join(metal_symbols)
    return False, ""


def classify_symmetry(bridge_atoms_info: List[Dict]) -> Tuple[str, str]:
    """
    Classify topological symmetry from bridgehead canonical ranks:
    - 0 bridgehead atoms (isolated/unsubstituted core)  -> ("", "unsubstituted")
    - 1 bridgehead atom                                 -> ("1", "mono")
    - >=2 bridgehead atoms with identical ranks         -> ("2"/"3"/..., "sym")
    - >=2 bridgehead atoms with distinct ranks          -> ("1-1"/"2-1"/..., "asym")
    """
    if not bridge_atoms_info:
        return "", "unsubstituted"

    topo_counter = Counter(item["topo_ranks"] for item in bridge_atoms_info)
    topo_eq_group = "-".join(str(count) for count in sorted(topo_counter.values(), reverse=True))

    if len(topo_counter) == 1 and len(bridge_atoms_info) == 1:
        sym_flag = "mono"
    elif len(topo_counter) == 1 and len(bridge_atoms_info) > 1:
        sym_flag = "sym"
    else:
        sym_flag = "asym"

    return topo_eq_group, sym_flag


def extract_hyperlinks_by_id(
    excel_file: str,
    target_cols: Tuple[str, ...] = ("figure", "cif"),
    id_col: str = "id",
) -> Dict[str, Dict[str, str]]:
    """Extract Excel hyperlinks keyed by crystal ID to prevent row-index misalignment."""
    wb = load_workbook(excel_file, data_only=False)
    ws = wb.active
    header_map = {cell.value: idx for idx, cell in enumerate(ws[1]) if cell.value is not None}

    if id_col not in header_map:
        return {}

    id_idx = header_map[id_col]
    valid_cols = [(col, header_map[col]) for col in target_cols if col in header_map]
    if not valid_cols:
        return {}

    links_by_id: Dict[str, Dict[str, str]] = {}
    for row in ws.iter_rows(min_row=2, values_only=False):
        row_id = row[id_idx].value
        if row_id is None:
            continue
        id_key = str(row_id)
        for col_name, col_idx in valid_cols:
            cell = row[col_idx]
            if cell.hyperlink and cell.hyperlink.target:
                target = str(cell.hyperlink.target).replace('"', '""')
                display_text = os.path.basename(cell.hyperlink.target).replace('"', '""')
                links_by_id.setdefault(id_key, {})[col_name] = f'=HYPERLINK("{target}", "{display_text}")'
    return links_by_id


def link_highlight(output_file: str, cols: Optional[List[str]] = None) -> None:
    """Apply standard blue-underlined hyperlink styling to formula cells in `cols`."""
    target_cols = list(cols) if cols is not None else ["figure", "cif"]
    wb = load_workbook(output_file)
    ws = wb.active
    link_style = Font(color="0000FF", underline="single")

    col_indices = [cell.column for cell in ws[1] if cell.value in target_cols]
    if col_indices:
        for row in ws.iter_rows(min_row=2):
            for cell in row:
                if cell.column in col_indices and cell.value and str(cell.value).startswith("="):
                    cell.font = link_style
    wb.save(output_file)


def analyze_crystal_components(
    cid: str,
    crystal,
    substruct_search,
    include_chirality: bool = True,
) -> Tuple[List[Dict], str]:
    """Annotate all distinct scaffold-bearing components in a single crystal."""
    seen_keys = set()
    records: List[Dict] = []
    rdkit_errors = 0

    for mol_idx, mol in enumerate(crystal.molecule.components):
        raw_smiles = mol.smiles
        has_valid_smiles = bool(raw_smiles and str(raw_smiles).strip())
        smiles = str(raw_smiles).strip() if has_valid_smiles else "NA"
        formula = mol.formula or ""

        dedup_key = (
            ("smi", smiles)
            if has_valid_smiles
            else ("no_smi", formula, len(mol.atoms), len(getattr(mol, "bonds", ())), mol_idx)
        )
        if dedup_key in seen_keys:
            continue

        matches = list(substruct_search.search(mol))
        if not matches:
            continue

        seen_keys.add(dedup_key)
        has_metal, metal = find_metal(mol)

        try:
            rdkit_mol = ccdc_to_rdkit(mol)
            if rdkit_mol is None:
                raise ValueError("MolFromMolBlock returned None")
            ranks = Chem.CanonicalRankAtoms(
                rdkit_mol,
                breakTies=False,
                includeChirality=include_chirality,
            )
        except Exception as exc:
            rdkit_errors += 1
            print(f"[WARN] Crystal {cid} component {mol_idx}: RDKit ranking failed: {exc}")
            records.append({
                "id": cid,
                "smiles": smiles,
                "topo_eq_group": "",
                "formula": formula,
                "sym_flag": "rdkit_error",
                "has_metal": has_metal,
                "metal": metal,
                "frag_matches": len(matches),
                "component_idx": mol_idx,
            })
            continue

        bridge_atoms_info: List[Dict] = []
        for match_id, match in enumerate(matches):
            match_atoms = list(match.match_atoms())
            match_idx_set = {atom.index for atom in match_atoms}
            for atom in match_atoms:
                atom_idx = atom.index
                neighbors = [n.index for n in atom.neighbours]
                if any(n_idx not in match_idx_set for n_idx in neighbors):
                    bridge_atoms_info.append({
                        "fragment_index": match_id,
                        "atom_idx": atom_idx,
                        "symbol": atom.atomic_symbol,
                        "topo_ranks": ranks[atom_idx],
                    })

        topo_eq_group, sym_flag = classify_symmetry(bridge_atoms_info)
        records.append({
            "id": cid,
            "smiles": smiles,
            "topo_eq_group": topo_eq_group,
            "formula": formula,
            "sym_flag": sym_flag,
            "has_metal": has_metal,
            "metal": metal,
            "frag_matches": len(matches),
            "component_idx": mol_idx,
        })

    if not records:
        return [], "no_substruct_match"
    if rdkit_errors == len(records):
        return records, "rdkit_error"
    if rdkit_errors > 0:
        return records, "partial_rdkit_error"
    return records, "ok"


def aggregate_crystal_records(cid: str, records: List[Dict], status: str) -> Dict:
    """Aggregate matched components into one row per crystal to maintain a strict 1:1 table."""
    if not records:
        return {
            "id": cid,
            "smiles_ccdc": "",
            "topo_eq_group": "",
            "formula": "",
            "sym_flag": "",
            "has_metal": False,
            "metal": "",
            "n_matched_components": 0,
            "total_frag_matches": 0,
            "match_status": status,
        }

    metals_union = sorted({m for r in records if r["metal"] for m in r["metal"].split(".")})
    return {
        "id": cid,
        "smiles_ccdc": " | ".join(r["smiles"] for r in records),
        "topo_eq_group": " | ".join(r["topo_eq_group"] for r in records),
        "formula": " | ".join(r["formula"] for r in records),
        "sym_flag": " | ".join(r["sym_flag"] for r in records),
        "has_metal": any(r["has_metal"] for r in records),
        "metal": ".".join(metals_union),
        "n_matched_components": len(records),
        "total_frag_matches": sum(r["frag_matches"] for r in records),
        "match_status": status,
    }


def process_excel(
    excel_file: str,
    out_excel: str,
    sub_smarts: str,
    expand_components: bool = False,
    include_chirality: bool = True,
    limit: Optional[int] = None,
) -> pd.DataFrame:
    from ccdc import io, search

    csd_reader = io.EntryReader("CSD")
    print(f"CSD version: {io.csd_version()}")

    df1 = pd.read_excel(excel_file, keep_default_na=False)
    if "id" not in df1.columns:
        raise KeyError(f"'id' column not found in {excel_file}. Available: {df1.columns.tolist()}")

    if limit is not None:
        df1 = df1.head(limit).copy()

    target_cols = ["figure", "cif"]
    links_by_id = extract_hyperlinks_by_id(excel_file, tuple(target_cols))
    for idx, row in df1.iterrows():
        id_key = str(row["id"])
        if id_key in links_by_id:
            for col_name, formula in links_by_id[id_key].items():
                if col_name in df1.columns:
                    df1.at[idx, col_name] = formula

    ss = search.SubstructureSearch()
    ss.add_substructure(search.SMARTSSubstructure(sub_smarts))

    results: List[Dict] = []
    status_counter: Counter = Counter()
    total = len(df1)
    mode = "expanded components" if expand_components else "1 row per crystal"
    print(f"Annotating {total} crystals ({mode})...")

    for row_num, (_, row) in enumerate(df1.iterrows(), start=1):
        cid = str(row["id"]).strip()
        try:
            crystal = csd_reader.crystal(cid)
        except Exception as exc:
            print(f"[WARN] ({row_num}/{total}) Failed to read CSD entry {cid}: {exc}")
            status_counter["csd_read_error"] += 1
            results.append(aggregate_crystal_records(cid, [], "csd_read_error"))
            continue

        comp_records, status = analyze_crystal_components(
            cid=cid,
            crystal=crystal,
            substruct_search=ss,
            include_chirality=include_chirality,
        )
        status_counter[status] += 1

        if expand_components:
            if comp_records:
                for rec in comp_records:
                    rec_out = dict(rec)
                    rec_out["smiles_ccdc"] = rec_out.pop("smiles")
                    rec_out["n_matched_components"] = len(comp_records)
                    rec_out["total_frag_matches"] = rec_out.pop("frag_matches")
                    rec_out["match_status"] = status
                    results.append(rec_out)
            else:
                results.append(aggregate_crystal_records(cid, [], status))
        else:
            results.append(aggregate_crystal_records(cid, comp_records, status))

        if row_num % 100 == 0 or row_num == total:
            print(f"Progress: {row_num}/{total}")

    df2 = pd.DataFrame(results)
    merged_df = df1.merge(df2, on="id", how="left")

    new_cols = [c for c in df2.columns if c != "id"]
    other_cols = [c for c in df1.columns if c != "id"]
    merged_df = merged_df[["id"] + new_cols + other_cols]

    merged_df.to_excel(out_excel, index=False, engine="openpyxl")
    link_highlight(output_file=out_excel, cols=target_cols)

    print("\n" + "=" * 60)
    print(f"Saved annotated table: {out_excel}")
    print(f"Input rows:  {len(df1)} (unique IDs: {df1['id'].nunique()})")
    print(f"Output rows: {len(merged_df)} (unique IDs: {merged_df['id'].nunique()})")
    print(f"Status summary: {dict(status_counter)}")
    print(f"sym_flag counts: {merged_df['sym_flag'].value_counts().to_dict()}")
    print("=" * 60)
    return merged_df


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Step 2: Annotate crystal formulas, metal content, and topological symmetry."
    )
    parser.add_argument(
        "--preset",
        choices=sorted(PRESETS.keys()),
        default="DMAC",
        help="Scaffold preset (DMAC / CZ / DPA).",
    )
    parser.add_argument("--input", dest="input_file", default=None, help="Override input Excel path.")
    parser.add_argument("--output", dest="output_file", default=None, help="Override output Excel path.")
    parser.add_argument("--smarts", default=None, help="Override scaffold SMARTS.")
    parser.add_argument(
        "--expand-components",
        action="store_true",
        help="Emit one row per matched component instead of aggregating per crystal.",
    )
    parser.add_argument(
        "--ignore-chirality",
        action="store_true",
        help="Ignore stereochemistry in RDKit CanonicalRankAtoms.",
    )
    parser.add_argument("--limit", type=int, default=None, help="Process only the first N rows.")
    return parser


def main() -> int:
    args = build_arg_parser().parse_args()
    cfg = PRESETS[args.preset]
    process_excel(
        excel_file=args.input_file or cfg["input"],
        out_excel=args.output_file or cfg["output"],
        sub_smarts=args.smarts or cfg["smarts"],
        expand_components=args.expand_components,
        include_chirality=not args.ignore_chirality,
        limit=args.limit,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
