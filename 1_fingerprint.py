"""
Step 1: Filter assembled ligands and compute Morgan fingerprints.

Input:  enamine_ligands.csv  (output of 0_build_enamine.py)
Output: <out_dir>/filtered_ligands.csv   — ligands passing drug-likeness filters
        <out_dir>/fingerprints.npy       — Morgan fp array (n_ligands × fp_size)

Memory strategy: two-pass chunked processing.
  Pass 1: stream CSV in chunks → filter → write filtered_ligands.csv row by row
  Pass 2: stream filtered CSV → compute FPs → write directly to preallocated
          memory-mapped .npy array (never holds the full array in RAM)
  Peak RAM ≈ chunksize × ~2 KB ≈ 1-2 GB regardless of library size.

Usage:
    python3 1_fingerprint.py --input enamine_ligands.csv --out_dir fp_out/

    # With custom filters / chunk size:
    python3 1_fingerprint.py --input enamine_ligands.csv --out_dir fp_out/ \\
        --mw_max 500 --logp_min 1 --logp_max 5 --hbd_max 3 --hba_max 8 \\
        --chunksize 500000
"""
import argparse
import os
from time import time

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, rdFingerprintGenerator


# ── Filters ──────────────────────────────────────────────────────────────────

def passes_filters(smi, mw_max, logp_min, logp_max, hbd_max, hba_max):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return False
    mw   = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)
    hbd  = Descriptors.NumHDonors(mol)
    hba  = Descriptors.NumHAcceptors(mol)
    # Exclude silicon-containing compounds (poor ADMET, common artefact)
    if any(a.GetAtomicNum() == 14 for a in mol.GetAtoms()):
        return False
    return (mw   <= mw_max and
            logp_min <= logp <= logp_max and
            hbd  <= hbd_max and
            hba  <= hba_max)


# ── Main ─────────────────────────────────────────────────────────────────────

def main(args):
    os.makedirs(args.out_dir, exist_ok=True)
    out_csv = os.path.join(args.out_dir, 'filtered_ligands.csv')
    out_npy = os.path.join(args.out_dir, 'fingerprints.npy')

    t_start = time()

    # ════════════════════════════════════════════════════════════════════════
    # Pass 1: filter — stream CSV in chunks, write filtered rows to out_csv
    #          (skipped with --resume if filtered_ligands.csv already exists)
    # ════════════════════════════════════════════════════════════════════════
    if args.resume and os.path.exists(out_csv):
        print(f"\n── Pass 1: SKIPPED (--resume, using existing filtered CSV) ──")
        print(f"  Counting rows...")
        with open(out_csv, 'rb') as _f:
            n_passed = sum(1 for _ in _f) - 1   # subtract header
        print(f"  {n_passed:,} rows in filtered_ligands.csv")
        if n_passed == 0:
            print("  [warn] Filtered CSV is empty — stopping.")
            return
    else:
        print(f"\n── Pass 1: drug-likeness filter ─────────────────────────────")
        print(f"  MW ≤ {args.mw_max}  |  logP {args.logp_min}–{args.logp_max}  "
              f"|  HBD ≤ {args.hbd_max}  |  HBA ≤ {args.hba_max}  |  no Si")
        print(f"  chunksize = {args.chunksize:,}")

        n_total = 0
        n_passed = 0
        first_chunk = True

        for chunk in pd.read_csv(args.input, chunksize=args.chunksize):
            mask = chunk['smiles'].apply(
                lambda s: passes_filters(s, args.mw_max, args.logp_min,
                                         args.logp_max, args.hbd_max, args.hba_max)
            )
            filtered = chunk[mask]
            filtered.to_csv(out_csv,
                            mode='w' if first_chunk else 'a',
                            header=first_chunk, index=False)
            n_total  += len(chunk)
            n_passed += len(filtered)
            first_chunk = False
            if n_total % (args.chunksize * 10) == 0:
                elapsed = time() - t_start
                print(f"  {n_total:>12,} read  |  {n_passed:>10,} passed  "
                      f"|  {elapsed:.0f}s  |  {n_total/elapsed:,.0f} rows/s")

        pct = 100 * n_passed / n_total if n_total else 0
        print(f"\n  Passed: {n_passed:,} / {n_total:,}  ({pct:.1f}%)")
        print(f"  Saved  → {out_csv}  ({time()-t_start:.0f}s elapsed)")

        if n_passed == 0:
            print("  [warn] No compounds passed filters — stopping.")
            return

        return

    # ════════════════════════════════════════════════════════════════════════
    # Pass 2: fingerprints — stream filtered CSV, write to preallocated memmap
    #
    # Uses np.lib.format.open_memmap so we write one chunk at a time and never
    # hold the full (n_passed × fp_size) array in RAM.
    # ════════════════════════════════════════════════════════════════════════
    print(f"\n── Pass 2: Morgan fingerprints (r={args.radius}, size={args.fp_size}) ──")
    array_gb = n_passed * args.fp_size / 1e9
    print(f"  Preallocating memmap: ({n_passed:,} × {args.fp_size})  int8  "
          f"≈ {array_gb:.1f} GB")

    fp_mm = np.lib.format.open_memmap(
        out_npy, mode='w+', dtype=np.int8, shape=(n_passed, args.fp_size)
    )
    gen = rdFingerprintGenerator.GetMorganGenerator(
        radius=args.radius, fpSize=args.fp_size
    )
    buf = np.zeros(args.fp_size, dtype=np.int8)

    row = 0
    n_bad = 0
    bad_rows = []   # row indices whose SMILES failed to parse
    t2 = time()

    for chunk in pd.read_csv(out_csv, chunksize=args.chunksize):
        for smi in chunk['smiles']:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                # Flag for later removal; write zeros as placeholder
                bad_rows.append(row)
                n_bad += 1
            else:
                DataStructs.ConvertToNumpyArray(gen.GetFingerprint(mol), buf)
                fp_mm[row] = buf
            row += 1
            if row % 500_000 == 0:
                elapsed = time() - t2
                print(f"  {row:>10,}/{n_passed:,}  ({elapsed:.0f}s  "
                      f"{row/elapsed:,.0f} fps/s)")

    del fp_mm   # flush and close memmap

    # ── Drop unparseable rows (should be ~0 after step 0) ──
    if n_bad:
        print(f"\n  [warn] {n_bad} SMILES failed RDKit parse — removing from "
              f"CSV and fingerprint array.")
        bad_set = set(bad_rows)
        keep = np.array([i for i in range(n_passed) if i not in bad_set])
        fp_trimmed = np.load(out_npy)[keep]
        np.save(out_npy, fp_trimmed)
        df_clean = pd.read_csv(out_csv)
        df_clean = df_clean.drop(index=list(bad_set)).reset_index(drop=True)
        df_clean.to_csv(out_csv, index=False)
        n_passed -= n_bad

    total = time() - t_start
    fp_shape = np.load(out_npy, mmap_mode='r').shape
    print(f"\n── Done ─────────────────────────────────────────────────────")
    print(f"  fingerprints.npy  shape={fp_shape}  ({total:.0f}s total)")
    print(f"  Next step:")
    print(f"    python3 1b_reference_filter.py \\")
    print(f"      --input   {out_csv} \\")
    print(f"      --fps     {out_npy} \\")
    print(f"      --out_dir <dir>/reference_filter/")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Filter assembled ligands and compute Morgan fingerprints.'
    )
    parser.add_argument('--input',     required=True,
                        help='Path to enamine_ligands.csv from step 0.')
    parser.add_argument('--out_dir',   default='fp_out',
                        help='Output directory (default: fp_out/).')
    parser.add_argument('--chunksize', type=int, default=500_000,
                        help='Rows per processing chunk (default: 500,000).')
    # Filter params
    parser.add_argument('--mw_max',    type=float, default=450,
                        help='Maximum MW (default: 450).')
    parser.add_argument('--logp_min',  type=float, default=2.0,
                        help='Minimum logP (default: 2.0).')
    parser.add_argument('--logp_max',  type=float, default=4.0,
                        help='Maximum logP (default: 4.0).')
    parser.add_argument('--hbd_max',   type=int,   default=2,
                        help='Maximum H-bond donors (default: 2).')
    parser.add_argument('--hba_max',   type=int,   default=7,
                        help='Maximum H-bond acceptors (default: 7).')
    # Fingerprint params
    parser.add_argument('--resume',     action='store_true',
                        help='Skip Pass 1 if filtered_ligands.csv already exists.')
    parser.add_argument('--fp_size',   type=int,   default=1024,
                        help='Morgan fingerprint bit size (default: 1024).')
    parser.add_argument('--radius',    type=int,   default=2,
                        help='Morgan radius (default: 2).')
    main(parser.parse_args())
