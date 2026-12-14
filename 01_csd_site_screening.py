#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 1: CSD Substructure Mining and Intermolecular Polymerization-Site Geometry Analysis.

This script queries the Cambridge Structural Database (CSD) via the CCDC Python API
using SMARTS templates with tagged potential electropolymerization sites (`[c:1]`),
reduces each crystal structure to P1 symmetry, builds a 2x2x2 supercell packing,
and quantifies intermolecular site-to-site distances (d), aromatic-ring plane normal
angles, and point-to-plane projection distances.

Reference workflow:
- DMAC (Ac unit) + CZ (carbazole) templates -> initial candidate pool (2,176 crystals
  in the reported CSD release).
- Outputs per-scaffold JSON caches, Excel descriptor tables, 2D diagrams, and raw CIFs
  (for local inspection only; raw CSD CIFs are not redistributed).
"""

import argparse
import json
import os
import re
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd


SMARTS_PRESETS: Dict[str, str] = {
    "DMAC": "[H]c1c([H])[c:1]([H])c([H])c2c1[N]c3c([H])c([H])[c:1]([H])c([H])c3C2(C([H])([H])[H])C([H])([H])[H]",
    "CZ": "[H]c1c2c(c3c([N]2)c([H])c([H])[c:1]([H])c3[H])c([H])[c:1]([H])c1[H]",
    "DPA": "[H]c1c([N]c2c([H])c([H])[c:1]([H])c([H])c2[H])c([H])c([H])[c:1]([H])c1[H]",
}

# Known CSD entries that cause CCDC packing failures or severe disorder timeouts
DEFAULT_SKIP_IDS = {
    "DIXLAB", "HUYMUM", "ILELIX", "LAVPUU", "LIDSOK", "LOQBIG",
    "NAVDEV", "PUZMAZ", "OGEWIK", "OMIHID", "OYIGAF", "POYVUV",
    "QALTEC", "QUJTOI", "RIBXIM", "TIDQOQ", "TOBDIZ", "WIHLAE",
}

TWO_LETTER_ELEMENTS = [
    "Cl", "Br", "Si", "Na", "Li", "Al", "Ca", "Cr", "Mn", "Fe", "Co", "Ni", "Cu",
    "Zn", "Ag", "Sn", "Sb", "Pt", "Au", "Hg", "Pb", "Bi", "Se", "Te", "Mg", "Ir",
    "In", "Ba", "Be", "Pd",
]


def tokenize_smarts(smarts: str) -> List[str]:
    """Tokenize a SMARTS/SMILES string while preserving bracketed atoms and 2-letter elements."""
    atom_pattern = re.compile(
        r"\[.*?\]"
        + "|" + r"(?:%s)" % "|".join(TWO_LETTER_ELEMENTS)
        + "|" + r"[A-Z]"
        + "|" + r"[cnops]"
        + "|" + r"."
    )
    return atom_pattern.findall(smarts)


def find_site_indices(smarts_dict: Dict[str, str], tag: int = 1) -> Dict[str, List[int]]:
    """Return 0-based atom indices carrying `:<tag>` (e.g. `[c:1]`) for each SMARTS template."""
    results: Dict[str, List[int]] = {}
    tag_str = f":{tag}"
    for name, smi in smarts_dict.items():
        tokens = tokenize_smarts(smi)
        indices: List[int] = []
        atom_idx = 0
        for tok in tokens:
            if tok.startswith("[") and tok.endswith("]"):
                if tag_str in tok:
                    indices.append(atom_idx)
                atom_idx += 1
            elif tok.isalpha() and tok not in {"R", "H"}:
                atom_idx += 1
        results[name] = indices
    return results


def plane_normal(coords: np.ndarray) -> np.ndarray:
    """Compute unit normal vector of the least-squares best-fit plane via SVD."""
    arr = np.asarray(coords, dtype=float)
    centroid = arr.mean(axis=0)
    _, _, vh = np.linalg.svd(arr - centroid)
    normal = vh[-1]
    return normal / np.linalg.norm(normal)


def angle_between_planes(coords1: np.ndarray, coords2: np.ndarray) -> float:
    """Return acute angle (0-90 deg) between the normals of two best-fit planes."""
    n1 = plane_normal(coords1)
    n2 = plane_normal(coords2)
    dot_product = np.clip(np.dot(n1, n2), -1.0, 1.0)
    return float(np.degrees(np.arccos(abs(dot_product))))


def point_plane_distance(point: np.ndarray, plane_coords: np.ndarray) -> float:
    """Return perpendicular distance from a 3D point to a least-squares best-fit plane."""
    arr = np.asarray(plane_coords, dtype=float)
    centroid = arr.mean(axis=0)
    normal = plane_normal(arr)
    return float(abs(np.dot(np.asarray(point, dtype=float) - centroid, normal)))


def calc_ring_geometry(
    ap2a: Dict[str, Tuple[float, float, float]],
    mol1,
    atom_label1: str,
    mol2,
    atom_label2: str,
) -> Optional[Tuple[float, float, float]]:
    """
    Compute aromatic-ring plane normal angle and bidirectional point-to-plane
    projection distances for a candidate intermolecular polymerization site pair.
    """
    ap = "-".join(sorted([atom_label1, atom_label2]))
    if ap in ap2a:
        return ap2a[ap]

    atom1 = next((a for a in mol1.atoms if a.label == atom_label1), None)
    atom2 = next((a for a in mol2.atoms if a.label == atom_label2), None)
    if atom1 is None or atom2 is None:
        return None

    ring1 = next((ring for ring in mol1.rings if atom1 in ring.atoms), None)
    ring2 = next((ring for ring in mol2.rings if atom2 in ring.atoms), None)
    if ring1 is None or ring2 is None:
        return None

    atom1_coords = np.array([atom1.coordinates.x, atom1.coordinates.y, atom1.coordinates.z])
    atom2_coords = np.array([atom2.coordinates.x, atom2.coordinates.y, atom2.coordinates.z])
    plane1_coords = np.array([[a.coordinates.x, a.coordinates.y, a.coordinates.z] for a in ring1.atoms])
    plane2_coords = np.array([[a.coordinates.x, a.coordinates.y, a.coordinates.z] for a in ring2.atoms])

    angle = angle_between_planes(plane1_coords, plane2_coords)
    proj1 = point_plane_distance(atom1_coords, plane2_coords)
    proj2 = point_plane_distance(atom2_coords, plane1_coords)
    ap2a[ap] = (angle, proj1, proj2)
    return ap2a[ap]


def dict_to_excel(results_dict: Dict[str, Dict], out_xlsx: str) -> None:
    """Export per-crystal screening measurements to Excel with relative hyperlinks."""
    if not results_dict:
        print(f"[WARN] No records to write to {out_xlsx}.")
        return

    first_entry = next(iter(results_dict.values()))
    base_cols = [k for k in first_entry.keys() if k != "measure"]
    excel_dir = os.path.dirname(os.path.abspath(out_xlsx))

    max_pairs = max(len(v.get("measure") or {}) for v in results_dict.values())
    pair_cols: List[str] = []
    for i in range(1, max_pairs + 1):
        pair_cols.extend([
            f"pair{i}_name",
            f"pair{i}_dist",
            f"pair{i}_angle",
            f"pair{i}_proj1",
            f"pair{i}_proj2",
        ])

    columns = base_cols + pair_cols
    rows = []
    for entry in results_dict.values():
        row = {c: None for c in columns}
        for col in base_cols:
            row[col] = entry.get(col)

        measures = entry.get("measure") or {}
        for i, (atom_pair, data) in enumerate(measures.items(), start=1):
            name = "-".join(atom_pair) if isinstance(atom_pair, (list, tuple)) else str(atom_pair)
            row[f"pair{i}_name"] = name
            row[f"pair{i}_dist"] = data.get("dist")
            row[f"pair{i}_angle"] = data.get("angle")
            row[f"pair{i}_proj1"] = data.get("proj1")
            row[f"pair{i}_proj2"] = data.get("proj2")
        rows.append(row)

    df = pd.DataFrame(rows, columns=columns)
    with pd.ExcelWriter(out_xlsx, engine="xlsxwriter") as writer:
        df.to_excel(writer, sheet_name="Sheet1", index=False)
        workbook = writer.book
        worksheet = writer.sheets["Sheet1"]
        link_format = workbook.add_format({"font_color": "blue", "underline": 1})

        for col_name in ("figure", "cif"):
            if col_name not in df.columns:
                continue
            col_idx = df.columns.get_loc(col_name)
            for excel_row, path in enumerate(df[col_name].fillna(""), start=1):
                if path:
                    rel_path = "external:" + os.path.relpath(path, excel_dir).replace(os.sep, "/")
                    worksheet.write_url(excel_row, col_idx, rel_path, link_format, os.path.basename(path))


def search_and_measure(
    name: str,
    smarts: str,
    output_dir: str = ".",
    dist_threshold: float = 5.0,
    angle_threshold: float = 45.0,
    angle_calc_cutoff: float = 6.0,
    max_packed_components: int = 1000,
    export_local_files: bool = True,
    limit: Optional[int] = None,
) -> str:
    """Query the CSD for `smarts` and measure intermolecular `[c:1]` site pairs."""
    from ccdc import diagram, io, search

    os.makedirs(output_dir, exist_ok=True)
    csd_reader = io.EntryReader("CSD")
    print(f"CSD version: {io.csd_version()}")
    print(f"=== Processing scaffold: {name} ===")

    target_idx = find_site_indices({name: smarts}, tag=1)[name]
    print(f"Tagged site atom indices ([c:1]): {target_idx}")

    id_cache_path = os.path.join(output_dir, f"{name}.json")
    if os.path.exists(id_cache_path):
        with open(id_cache_path, "r", encoding="utf-8") as f:
            ids = json.load(f)
        print(f"Loaded {len(ids)} cached CSD refcodes from {id_cache_path}")
    else:
        ss_csd = search.SubstructureSearch()
        ss_csd.add_substructure(search.SMARTSSubstructure(smarts))
        all_hits = ss_csd.search(csd_reader)
        ids = sorted({hit.identifier for hit in all_hits})
        with open(id_cache_path, "w", encoding="utf-8") as f:
            json.dump(ids, f, ensure_ascii=False, indent=2)
        print(f"Found {len(ids)} CSD hits; saved refcode list to {id_cache_path}")

    if limit is not None:
        ids = ids[:limit]

    out_json_path = os.path.join(output_dir, f"{name}_measure.json")
    if os.path.exists(out_json_path):
        with open(out_json_path, "r", encoding="utf-8") as f:
            id2measure = json.load(f)
        print(f"Resuming from existing results: {len(id2measure)}/{len(ids)} entries")
    else:
        id2measure = {}

    ss_mol = search.SubstructureSearch()
    ss_mol.add_substructure(search.SMARTSSubstructure(smarts))

    fig_dir = os.path.join(output_dir, "figure")
    cif_dir = os.path.join(output_dir, "cif")
    if export_local_files:
        os.makedirs(fig_dir, exist_ok=True)
        os.makedirs(cif_dir, exist_ok=True)

    total = len(ids)
    for idx_i, cid in enumerate(ids, start=1):
        if cid in id2measure:
            continue
        if cid in DEFAULT_SKIP_IDS:
            print(f"[{idx_i}/{total}] Skipping known problematic entry: {cid}")
            continue

        crystal = csd_reader.crystal(cid)
        p1_crys = crystal.reduce_symmetry_to_p1()
        nmol = len(p1_crys.molecule.components)
        packed = p1_crys.packing(((0, 0, 0), (2, 2, 2)), "AnyAtomIncluded")

        if len(packed.components) > max_packed_components:
            print(f"[{idx_i}/{total}] Skipping {cid}: packed components ({len(packed.components)}) > {max_packed_components}")
            continue

        mol_atom2coords: Dict[Tuple[int, str], np.ndarray] = {}
        matched_mol: List[int] = []
        total_match = 0
        matched_smiles = set()

        for mol_idx, mol in enumerate(packed.components):
            mm = list(ss_mol.search(mol))
            if mm:
                total_match += len(mm)
                matched_mol.append(mol_idx)
                if mol.smiles:
                    matched_smiles.add(mol.smiles)
            for m in mm:
                for atom_pos, atom in enumerate(m.match_atoms()):
                    if atom_pos in target_idx:
                        coords = np.round([atom.coordinates.x, atom.coordinates.y, atom.coordinates.z], decimals=2)
                        mol_atom2coords[(mol_idx, atom.label)] = coords

        items = list(mol_atom2coords.items())
        n_match_per_mol = total_match / len(matched_mol) if matched_mol else 0.0

        out_dict: Dict[Tuple[int, int, str, str], float] = {}
        ap2a: Dict[str, Tuple[float, float, float]] = {}
        for i in range(len(items)):
            (mi, ai), coord_i = items[i]
            for j in range(i + 1, len(items)):
                (mj, aj), coord_j = items[j]
                if mi == mj:
                    continue
                d = float(np.linalg.norm(coord_i - coord_j))
                out_dict[(mi, mj, ai, aj)] = d
                if d < angle_calc_cutoff:
                    calc_ring_geometry(ap2a, packed.components[mi], ai, packed.components[mj], aj)

        sorted_out = {k: float(np.round(v, 3)) for k, v in sorted(out_dict.items(), key=lambda kv: kv[1])}
        all_smi = ".".join(sorted(matched_smiles)) if matched_smiles else "NA"

        no_dup: Dict[str, List[float]] = defaultdict(list)
        for (_, _, ai, aj), dist in sorted_out.items():
            key = "-".join(sorted([ai, aj]))
            no_dup[key].append(dist)
        ap2d = dict(sorted(((k, min(v)) for k, v in no_dup.items()), key=lambda kv: kv[1]))

        ap2m = {}
        for ap, d in ap2d.items():
            if ap in ap2a:
                ap2m[ap] = {"dist": d, "angle": ap2a[ap][0], "proj1": ap2a[ap][1], "proj2": ap2a[ap][2]}
            else:
                ap2m[ap] = {"dist": d, "angle": None, "proj1": None, "proj2": None}

        out_pic_path = ""
        out_cif_path = ""
        if export_local_files:
            out_pic_path = os.path.join(fig_dir, f"{cid}_cry.png")
            diagram.DiagramGenerator().image(crystal.molecule).save(out_pic_path, dpi=(300, 300))
            out_cif_path = os.path.join(cif_dir, f"{cid}_raw.cif")
            with io.CrystalWriter(out_cif_path) as writer:
                writer.write(crystal)

        volume = float(p1_crys.cell_volume)
        valid_pair = sum(
            1
            for mdata in ap2m.values()
            if mdata["dist"] <= dist_threshold
            and mdata["angle"] is not None
            and mdata["angle"] <= angle_threshold
        )

        id2measure[cid] = {
            "id": cid,
            "smiles": all_smi,
            "figure": out_pic_path,
            "cif": out_cif_path,
            "valid_pair_in_P1": valid_pair,
            "volume": volume,
            "pair_density n/(nm^3)": valid_pair / volume * 1000.0 if volume > 0 else 0.0,
            "nmol_in_P1": nmol,
            "nmol_matched_in_P1": len(matched_mol),
            "matched_frag_per_mol": n_match_per_mol,
            "measure": ap2m,
        }

        with open(out_json_path, "w", encoding="utf-8") as f:
            json.dump(id2measure, f, ensure_ascii=False, indent=2)

        sys.stdout.write(f"\r[{idx_i}/{total}] {cid}: nmol={nmol}, frag/mol={n_match_per_mol:.1f}, valid_pairs={valid_pair}   ")
        sys.stdout.flush()

    print()
    excel_output = os.path.join(output_dir, f"{name}_measure.xlsx")
    dict_to_excel(id2measure, excel_output)
    print(f"Saved screening table: {excel_output} ({len(id2measure)} crystals)")
    return excel_output


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Step 1: CSD substructure mining and intermolecular polymerization-site geometry screening."
    )
    parser.add_argument(
        "--scaffolds",
        nargs="+",
        choices=sorted(SMARTS_PRESETS.keys()),
        default=["DMAC", "CZ"],
        help="Scaffold templates to screen (default: DMAC CZ).",
    )
    parser.add_argument("--output-dir", default=".", help="Directory for JSON caches and Excel outputs.")
    parser.add_argument("--dist-threshold", type=float, default=5.0, help="Distance cutoff in Angstrom (default: 5.0).")
    parser.add_argument("--angle-threshold", type=float, default=45.0, help="Plane-normal angle cutoff in degrees (default: 45.0).")
    parser.add_argument("--max-packed", type=int, default=1000, help="Skip supercells exceeding this many components.")
    parser.add_argument("--no-local-files", action="store_true", help="Do not write local PNG diagrams or raw CIFs.")
    parser.add_argument("--limit", type=int, default=None, help="Process only the first N hits per scaffold (testing).")
    return parser


def main() -> int:
    args = build_arg_parser().parse_args()
    for name in args.scaffolds:
        search_and_measure(
            name=name,
            smarts=SMARTS_PRESETS[name],
            output_dir=args.output_dir,
            dist_threshold=args.dist_threshold,
            angle_threshold=args.angle_threshold,
            max_packed_components=args.max_packed,
            export_local_files=not args.no_local_files,
            limit=args.limit,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
