#!/usr/bin/env python3
"""
1b_reference_filter.py — Filter assembled enamine ligands by similarity to
                          known TgCPL lead compounds.

After 1_fingerprint.py has applied drug-likeness filters, this script further
narrows the library by Tanimoto similarity to the best TgCPL leads from the
paper (Cpd1, Cpd12, Cpd13, Cpd18).  Compounds with max Tanimoto >= --min_sim
(default 0.30) to any reference lead pass.

Optionally applies TgCPL-specific structural filters grounded in the SAR:
  --require_basic_n  : at least one basic sp3 N (engages TgCPL Glu75/Asp218)
  --require_scaffold : cyanotriazine-morpholine warhead must be present

Scientific rationale
--------------------
TgCPL's S2 pocket is narrow and predominantly acidic (Glu75, Asp218, Asp78),
while HsCPL's S2 is larger and hydrophobic.  High-selectivity leads carry a
basic amine at P2 that contacts these acidic residues.  Requiring a basic N
therefore enriches for TgCPL-selective chemotypes and strips compounds whose
P2 would fit HsCPL better.

Compounds are ranked by their max Tanimoto to any reference lead.  The
filtered fingerprint array is written alongside the filtered CSV so
2_cluster_pick.py can consume it directly without re-fingerprinting.

Memory strategy
---------------
  - fingerprints.npy loaded as a read-only memory-map (never fully in RAM)
  - input CSV streamed in chunks (default 100,000 rows)
  - Tanimoto computed as vectorised numpy matrix ops on each chunk
  - substructure filters applied only to Tanimoto-passing compounds
  - output fingerprints written directly to a preallocated memmap
  Peak RAM ≈ chunksize × ~1 KB ≈ 1 GB regardless of library size.

Usage
-----
  python 1b_reference_filter.py \\
      --input   fp_out/filtered_ligands.csv \\
      --fps     fp_out/fingerprints.npy \\
      --out_dir sim_out \\
      --min_sim 0.30 \\
      --require_basic_n \\
      --require_scaffold

Outputs (all in --out_dir)
--------------------------
  similar_ligands.csv          filtered ligand table (+ tanimoto_max column)
  similar_fps.npy              fingerprint rows aligned to similar_ligands.csv
  reference_filter_report.txt  stats per reference lead + filter tallies

Pipeline position
-----------------
  0_build_enamine.py      ->  enamine_ligands.csv
  1_fingerprint.py        ->  filtered_ligands.csv  fingerprints.npy
  1b_reference_filter.py  ->  similar_ligands.csv   similar_fps.npy    <- this
  2_cluster_pick.py       ->  picked_ligands.csv
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

# ---------------------------------------------------------------------------
# Reference leads from: TgCPL Main Draft 6 / ShEPhERD-for-TgCPL leads.tsv
# Cpd18 is the best lead (207 nM TgCPL, 33x selectivity).
# Cpd12/13 have the best selectivity (cyclohexyl/cycloheptyl P3).
# Cpd1 is included for completeness (parent compound, lowest selectivity).
# ---------------------------------------------------------------------------
TGCPL_LEADS: dict[str, str] = {
    "Cpd1":  "CCN(CC)CCN(Cc1ccc(F)cc1)c1nc(C#N)nc(N2CCOCC2)n1",
    "Cpd12": "CCN(CC)CCN(c1nc(C#N)nc(N2CCOCC2)n1)C(c1ccc(F)cc1)C1CCCCC1",
    "Cpd13": "CCN(CC)CCN(c1nc(C#N)nc(N2CCOCC2)n1)C(c1ccc(F)cc1)C1CCCCCC1",
    "Cpd18": "N#Cc1nc(N2CCOCC2)nc(N(CCC2CCNCC2)C(c2ccc(F)cc2)C2CCCCC2)n1",
}

# SMARTS for structural filters
_BASIC_N_SMARTS       = "[NX3;H0,H1,H2;!$(NC=O);!$(NS=O);!$(NC=[NH]);!n]"
_CYANOTRIAZINE_SMARTS = "N#Cc1ncncn1"
_MORPHOLINE_SMARTS    = "N1CCOCC1"


def _morgan_fp(mol: Chem.Mol, radius: int, fp_size: int) -> DataStructs.ExplicitBitVect:
    return rdFingerprintGenerator.GetMorganGenerator(
        radius=radius, fpSize=fp_size
    ).GetFingerprint(mol)


def _bv_to_numpy(bv: DataStructs.ExplicitBitVect) -> np.ndarray:
    arr = np.zeros(len(bv), dtype=np.int8)
    DataStructs.ConvertToNumpyArray(bv, arr)
    return arr


def build_ref_fps(
    radius: int, fp_size: int
) -> tuple[list[str], np.ndarray]:
    """Return (names, ref_np) where ref_np is shape (R, fp_size) int8."""
    names, arrays = [], []
    for name, smi in TGCPL_LEADS.items():
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"  WARNING: could not parse reference SMILES for {name}",
                  file=sys.stderr)
            continue
        bv = _morgan_fp(mol, radius, fp_size)
        arrays.append(_bv_to_numpy(bv))
        names.append(name)
    if not names:
        sys.exit("ERROR: no valid reference fingerprints.")
    return names, np.array(arrays, dtype=np.int8)   # (R, fp_size)


def tanimoto_to_refs(chunk_fp: np.ndarray, ref_np: np.ndarray) -> np.ndarray:
    """Vectorised Tanimoto: chunk_fp (n×D) int8, ref_np (R×D) int8 → (n×R) float32."""
    c = chunk_fp.astype(np.int32)   # avoid int8 overflow in dot
    r = ref_np.astype(np.int32)
    inter = c @ r.T                              # (n, R)
    c_sum = c.sum(axis=1, keepdims=True)         # (n, 1)
    r_sum = r.sum(axis=1)                        # (R,)
    union = c_sum + r_sum[None, :] - inter       # (n, R)
    with np.errstate(invalid='ignore'):
        sims = np.where(union > 0,
                        inter.astype(np.float32) / union.astype(np.float32),
                        0.0).astype(np.float32)
    return sims


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--input",     required=True,
                   help="filtered_ligands.csv from 1_fingerprint.py")
    p.add_argument("--fps",       required=True,
                   help="fingerprints.npy from 1_fingerprint.py (rows aligned to --input)")
    p.add_argument("--out_dir",   default="sim_out",
                   help="output directory (default: sim_out)")
    p.add_argument("--min_sim",   type=float, default=0.30,
                   help="minimum Tanimoto to any reference lead (default: 0.30); ignored when --max_sim is set")
    p.add_argument("--max_sim",   type=float, default=None,
                   help="novelty mode: keep compounds with max Tanimoto < this threshold to any ref lead")
    p.add_argument("--chunksize", type=int,   default=100_000,
                   help="rows per processing chunk (default: 100,000)")
    p.add_argument("--radius",    type=int,   default=2,
                   help="Morgan FP radius (default: 2; must match 1_fingerprint.py)")
    p.add_argument("--fp_size",   type=int,   default=1024,
                   help="FP bit size (default: 1024; must match 1_fingerprint.py)")
    p.add_argument("--require_basic_n",  action="store_true",
                   help="require at least one basic sp3 N (enriches for TgCPL S2 contacts)")
    p.add_argument("--require_scaffold", action="store_true",
                   help="require the cyanotriazine-morpholine warhead")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    t0 = time.perf_counter()

    # -----------------------------------------------------------------------
    # Build reference fingerprints (numpy arrays, tiny)
    # -----------------------------------------------------------------------
    print("Building reference fingerprints ...")
    ref_names, ref_np = build_ref_fps(args.radius, args.fp_size)
    print(f"  References: {', '.join(ref_names)}")

    # -----------------------------------------------------------------------
    # Load fingerprint array as read-only memory-map (stays on disk)
    # -----------------------------------------------------------------------
    print(f"Memory-mapping {args.fps} ...")
    fps_arr = np.load(args.fps, mmap_mode='r')
    n_total, fp_size = fps_arr.shape
    print(f"  Shape: ({n_total:,} × {fp_size})  — never fully loaded into RAM")

    # -----------------------------------------------------------------------
    # Compile substructure patterns (needed only if filters requested)
    # -----------------------------------------------------------------------
    basic_n_patt = Chem.MolFromSmarts(_BASIC_N_SMARTS)   if args.require_basic_n  else None
    cn_patt      = Chem.MolFromSmarts(_CYANOTRIAZINE_SMARTS) if args.require_scaffold else None
    morph_patt   = Chem.MolFromSmarts(_MORPHOLINE_SMARTS)    if args.require_scaffold else None

    # -----------------------------------------------------------------------
    # Pass 1: stream CSV + mmap chunks → score every compound
    # Result arrays live in RAM but are small (~500 MB for 20 M compounds)
    # -----------------------------------------------------------------------
    print(f"\nScoring {n_total:,} compounds in chunks of {args.chunksize:,} ...")
    tanimoto_max     = np.full(n_total, -1.0, dtype=np.float32)
    tanimoto_per_ref = np.full((n_total, len(ref_names)), -1.0, dtype=np.float32)
    basic_n_flag     = np.zeros(n_total, dtype=bool)
    scaffold_flag    = np.zeros(n_total, dtype=bool)

    smiles_col = None
    row = 0
    for df_chunk in pd.read_csv(args.input, chunksize=args.chunksize):
        if smiles_col is None:
            smiles_col = "smiles" if "smiles" in df_chunk.columns else df_chunk.columns[1]
        end = row + len(df_chunk)

        # Vectorised Tanimoto from memmap slice
        chunk_fp = fps_arr[row:end]          # reads pages from disk
        sims = tanimoto_to_refs(chunk_fp, ref_np)   # (chunk, R)
        tanimoto_per_ref[row:end] = sims
        tanimoto_max[row:end] = sims.max(axis=1)

        # Structural filters (only if requested — iterates SMILES once)
        if basic_n_patt is not None or cn_patt is not None:
            for i, smi in enumerate(df_chunk[smiles_col]):
                mol = Chem.MolFromSmiles(str(smi))
                if mol is None:
                    continue
                if basic_n_patt is not None:
                    basic_n_flag[row + i] = mol.HasSubstructMatch(basic_n_patt)
                if cn_patt is not None:
                    scaffold_flag[row + i] = (mol.HasSubstructMatch(cn_patt) and
                                              mol.HasSubstructMatch(morph_patt))
        row = end
        if row % (args.chunksize * 10) == 0 or row == n_total:
            elapsed = time.perf_counter() - t0
            print(f"  {row:>10,}/{n_total:,}  "
                  f"elapsed {elapsed:.0f}s  "
                  f"({row/elapsed:.0f} cpd/s)", flush=True)

    # -----------------------------------------------------------------------
    # Apply filters
    # -----------------------------------------------------------------------
    if args.max_sim is not None:
        keep = tanimoto_max < args.max_sim
    else:
        keep = tanimoto_max >= args.min_sim
    n_after_sim = int(keep.sum())

    n_after_basic_n  = n_after_sim
    n_after_scaffold = n_after_sim

    if args.require_basic_n:
        keep &= basic_n_flag
        n_after_basic_n = int(keep.sum())

    if args.require_scaffold:
        keep &= scaffold_flag
        n_after_scaffold = int(keep.sum())

    n_keep = int(keep.sum())
    if args.max_sim is not None:
        print(f"\n  Tanimoto < {args.max_sim:.2f} (novelty): {n_after_sim:,}")
    else:
        print(f"\n  Tanimoto >= {args.min_sim:.2f}: {n_after_sim:,}")
    if args.require_basic_n:
        print(f"  + basic N:               {n_after_basic_n:,}")
    if args.require_scaffold:
        print(f"  + scaffold:              {n_after_scaffold:,}")
    print(f"  PASSED:                  {n_keep:,}  ({100*n_keep/max(n_total,1):.1f}%)")

    if n_keep == 0:
        print("  [warn] No compounds passed — stopping.")
        return

    # -----------------------------------------------------------------------
    # Write output fingerprints via preallocated memmap (never loads full array)
    # -----------------------------------------------------------------------
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    npy_path = out_dir / "similar_fps.npy"
    csv_path = out_dir / "similar_ligands.csv"
    rpt_path = out_dir / "reference_filter_report.txt"

    print(f"\nWriting {n_keep:,} fingerprints → {npy_path} ...")
    fp_out_mm = np.lib.format.open_memmap(
        npy_path, mode='w+', dtype=np.int8, shape=(n_keep, fp_size)
    )
    out_row = 0
    for start in range(0, n_total, args.chunksize):
        end = min(start + args.chunksize, n_total)
        chunk_keep = keep[start:end]
        n_chunk_keep = int(chunk_keep.sum())
        if n_chunk_keep:
            fp_out_mm[out_row:out_row + n_chunk_keep] = fps_arr[start:end][chunk_keep]
            out_row += n_chunk_keep
    del fp_out_mm   # flush

    # -----------------------------------------------------------------------
    # Write output CSV (stream input again, keep matching rows)
    # -----------------------------------------------------------------------
    print(f"Writing {n_keep:,} compounds → {csv_path} ...")
    row = 0
    first = True
    for df_chunk in pd.read_csv(args.input, chunksize=args.chunksize):
        end = row + len(df_chunk)
        chunk_keep = keep[row:end]
        df_pass = df_chunk[chunk_keep].copy()
        if len(df_pass):
            df_pass["tanimoto_max"] = tanimoto_max[row:end][chunk_keep]
            for j, name in enumerate(ref_names):
                df_pass[f"tanimoto_{name}"] = tanimoto_per_ref[row:end][chunk_keep, j]
            df_pass.to_csv(csv_path, mode='w' if first else 'a',
                           header=first, index=False)
            first = False
        row = end

    # -----------------------------------------------------------------------
    # Sort output CSV by tanimoto_max descending
    # -----------------------------------------------------------------------
    df_out = pd.read_csv(csv_path)
    df_out.sort_values("tanimoto_max", ascending=False, inplace=True)
    df_out.reset_index(drop=True, inplace=True)
    df_out.to_csv(csv_path, index=False)

    elapsed = time.perf_counter() - t0

    # -----------------------------------------------------------------------
    # Report
    # -----------------------------------------------------------------------
    report_lines = [
        "=" * 60,
        "TgCPL reference similarity filter report",
        "=" * 60,
        f"Input compounds (drug-like):  {n_total:>10,}",
        "",
        "Filter funnel:",
        (f"  Tanimoto < {args.max_sim:.2f} (novelty mode):  {n_after_sim:>10,}"
         if args.max_sim is not None else
         f"  Tanimoto >= {args.min_sim:.2f} to any ref: {n_after_sim:>10,}"),
    ]
    if args.require_basic_n:
        report_lines.append(f"  + basic N required:          {n_after_basic_n:>10,}")
    if args.require_scaffold:
        report_lines.append(f"  + scaffold required:         {n_after_scaffold:>10,}")
    report_lines += [
        f"  PASSED (written to CSV):     {n_keep:>10,}",
        f"  Retention:                   {100*n_keep/max(n_total,1):.1f}%",
        "",
        "Per-reference similarity stats (over passing compounds):",
    ]
    for j, name in enumerate(ref_names):
        col = df_out[f"tanimoto_{name}"]
        report_lines.append(
            f"  {name:6s}  mean={col.mean():.3f}  "
            f"median={col.median():.3f}  max={col.max():.3f}"
        )
    report_lines += [
        "",
        "Top 10 by tanimoto_max:",
    ]
    top10_cols = ["smiles", "tanimoto_max"] + [f"tanimoto_{n}" for n in ref_names]
    top10_cols = [c for c in top10_cols if c in df_out.columns]
    report_lines.append(df_out.head(10)[top10_cols].to_string(index=False))
    report_lines += [
        "",
        f"Elapsed: {elapsed:.1f}s",
        "",
        "Output files:",
        f"  {csv_path}",
        f"  {npy_path}",
        "=" * 60,
    ]

    report_text = "\n".join(report_lines)
    print()
    print(report_text)
    rpt_path.write_text(report_text)

    print(f"\nDone. {n_keep:,} compounds written to {out_dir}/")
    print(f"Pass these to 2_cluster_pick.py:")
    print(f"  python 2_cluster_pick.py \\")
    print(f"      --fingerprints {npy_path} \\")
    print(f"      --ligands      {csv_path} \\")
    print(f"      --out_dir      cluster_out")


if __name__ == "__main__":
    main()
