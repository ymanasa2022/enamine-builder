#!/usr/bin/env python3
"""
4_analysis.py  —  TgCPL ENAMINE covalent campaign · post-docking hit analysis
-------------------------------------------------------------------------------
Step 4 in the enamine-builder pipeline. Takes the docking predictions CSV,
selects the top-N ligands by score, then computes properties and optionally
queries ENAMINE for pricing.

Workflow
--------
  Input CSV (docking predictions)
      ↓  sort by docking score, keep top-N
  Top-N hits
      ↓  SA Score · QED · Lipinski Ro5 · RotB · TPSA
  Scored hits
      ↓  (--enamine) ENAMINE Store REST API  → price / availability
  Excel workbook  (3 sheets: All Top-N, Ro5 Pass, Best Tractable)
  + flat CSV alongside the .xlsx

Computed columns
----------------
  sa_score        Ertl & Schuffenhauer 2009 (1–10, lower = easier)
  qed             Bickerton et al. 2012 (0–1, higher = more drug-like)
  mw              Exact molecular weight (Da)
  logp            Wildman–Crippen LogP
  hbd / hba       H-bond donors / acceptors
  rotb            Rotatable bonds
  tpsa            Topological polar surface area (Ų)
  ro5_pass        True if 0 Lipinski violations (MW≤500, LogP≤5, HBD≤5, HBA≤10)
  ro5_violations  Count of violated rules (0–4)
  enamine_price_usd_mg   Cheapest price per mg in USD  (--enamine only)
  enamine_availability   Catalogue availability string (--enamine only)
  enamine_ship_days      Estimated shipping days       (--enamine only)

Usage
-----
  # Score top-200 hits:
  python3 4_analysis.py \\
      --input   results/docking/predictions.csv \\
      --output  results/analysis/tgcpl_top200.xlsx \\
      --top-n   200

  # Score top-50 hits AND fetch ENAMINE pricing:
  python3 4_analysis.py \\
      --input   results/docking/predictions.csv \\
      --output  results/analysis/tgcpl_top50.xlsx \\
      --top-n   50 \\
      --enamine

  # Via SLURM (see slurm/04_analysis.sh):
  sbatch slurm/04_analysis.sh

Required input columns
----------------------
  smiles           SMILES string (also accepted: 'SMILES')
  substance_id     ENAMINE catalogue ID, e.g. VMCC-1234567 (also: 'Substance ID')
  <score-col>      Docking score column; auto-detected or set via --score-col.
                   The script looks for columns matching: score, docking, affinity,
                   delta_g, boltz.  First match wins.  Scores are sorted ascending
                   (more negative = better, as is standard for docking).

All other columns in the input are preserved in the output.
"""

import argparse
import sys
import os
import time
import requests
import pandas as pd

# ── RDKit ──────────────────────────────────────────────────────────────────────
try:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, QED, rdMolDescriptors
except ImportError:
    sys.exit(
        "[ERROR] RDKit not found.  Activate the conda environment:\n"
        "  source /nfs/turbo/umms-maom/ymanasa/miniconda3/etc/profile.d/conda.sh\n"
        "  conda activate boltz_analysis_env"
    )

# ── SA Score loader ────────────────────────────────────────────────────────────
def _load_sascorer():
    """Try three common install locations for the RDKit SA Score contrib module."""
    for attempt in [
        # 1. standard rdkit package (rdkit ≥ 2022.09 ships Contrib)
        lambda: __import__('rdkit.Contrib.SA_Score.sascorer', fromlist=['sascorer']),
        # 2. RDConfig path (older conda rdkit)
        lambda: (
            sys.path.append(
                os.path.join(__import__('rdkit').RDConfig.RDContribDir, 'SA_Score')
            ),
            __import__('sascorer'),
        )[1],
        # 3. sascorer installed as standalone pip package
        lambda: __import__('sascorer'),
    ]:
        try:
            return attempt()
        except Exception:
            continue
    return None

_sascorer = _load_sascorer()
if _sascorer is None:
    print(
        "[WARN] SA Score module not found — sa_score column will be NaN.\n"
        "       Fix: conda install -c conda-forge rdkit  (ships Contrib/SA_Score)"
    )

# ── Auto-detect docking score column ──────────────────────────────────────────
_SCORE_KEYWORDS = ['score', 'docking', 'affinity', 'delta_g', 'boltz', 'glide', 'vina']

def _find_score_col(df: pd.DataFrame, hint: str | None) -> str | None:
    if hint and hint in df.columns:
        return hint
    lower = {c.lower(): c for c in df.columns}
    for kw in _SCORE_KEYWORDS:
        for col_lower, col in lower.items():
            if kw in col_lower and pd.api.types.is_numeric_dtype(df[col]):
                return col
    return None

# ── Property calculation ───────────────────────────────────────────────────────
_EMPTY = dict(
    sa_score=float('nan'), qed=float('nan'),
    mw=float('nan'), logp=float('nan'),
    hbd=float('nan'), hba=float('nan'),
    rotb=float('nan'), tpsa=float('nan'),
    ro5_pass=None, ro5_violations=float('nan'),
    mol_ok=False,
)

def calc_props(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return _EMPTY.copy()

    mw   = Descriptors.ExactMolWt(mol)
    logp = Descriptors.MolLogP(mol)
    hbd  = rdMolDescriptors.CalcNumHBD(mol)
    hba  = rdMolDescriptors.CalcNumHBA(mol)
    rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    viols = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)

    qed_val = float('nan')
    try:
        qed_val = QED.qed(mol)
    except Exception:
        pass

    sa_val = float('nan')
    if _sascorer:
        try:
            sa_val = _sascorer.calculateScore(mol)
        except Exception:
            pass

    return dict(
        sa_score=round(sa_val, 3),
        qed=round(qed_val, 3),
        mw=round(mw, 2),
        logp=round(logp, 3),
        hbd=int(hbd), hba=int(hba),
        rotb=int(rotb), tpsa=round(tpsa, 2),
        ro5_pass=(viols == 0),
        ro5_violations=viols,
        mol_ok=True,
    )

# ── ENAMINE REST API ───────────────────────────────────────────────────────────
# Official ENAMINE Store API v1  (substance IDs: VMCC-XXXXXXX format)
_ENAMINE_URL = "https://enaminestore.com/api/v1/catalogue"
_ENAMINE_HDR = {"Accept": "application/json"}
_THROTTLE_S  = 0.3   # polite rate limit — ~200 req/min


def _cheapest_per_mg(packs: list) -> float | None:
    best = None
    for p in packs:
        amt  = p.get('amount', 0)   # mg
        cost = p.get('price',  0)   # USD
        if amt and cost:
            ppm = cost / amt
            if best is None or ppm < best:
                best = ppm
    return round(best, 4) if best else None


def lookup_enamine(substance_id: str, retries: int = 3) -> dict:
    """Query ENAMINE Store for price (USD/mg) and availability."""
    out = {
        'enamine_price_usd_mg': None,
        'enamine_availability': None,
        'enamine_ship_days':    None,
    }
    params = {
        'query':    substance_id,
        'mode':     'exact',
        'currency': 'USD',
        'test':     'false',
    }
    for attempt in range(retries):
        try:
            r = requests.get(
                _ENAMINE_URL, params=params,
                headers=_ENAMINE_HDR, timeout=12,
            )
            if r.status_code == 429:          # rate limited
                time.sleep(2 ** attempt + 1)
                continue
            if r.status_code != 200:
                break
            data = r.json()
            hits = data if isinstance(data, list) else data.get('data', [])
            if not hits:
                break
            h = hits[0]
            out['enamine_price_usd_mg'] = _cheapest_per_mg(h.get('packs', []))
            out['enamine_availability'] = h.get('availability', h.get('status'))
            out['enamine_ship_days']    = h.get('deliveryDays')
            break
        except requests.RequestException as exc:
            if attempt == retries - 1:
                print(f"  [WARN] ENAMINE API ({substance_id}): {exc}")
            else:
                time.sleep(1)
    return out

# ── Excel output ───────────────────────────────────────────────────────────────
# Fixed column display order; extra columns from input are inserted after 'smiles'
_COL_ORDER = [
    'substance_id', 'smiles',
    # ← extras preserved from docking CSV go here (score col, cluster, umap, …)
    'sa_score', 'qed',
    'mw', 'logp', 'hbd', 'hba', 'rotb', 'tpsa',
    'ro5_pass', 'ro5_violations',
    'enamine_price_usd_mg', 'enamine_availability', 'enamine_ship_days',
]
_COL_LABELS = {
    'substance_id':          'Catalog ID',
    'smiles':                'SMILES',
    'sa_score':              'SA Score\n(1–10)',
    'qed':                   'QED\n(0–1)',
    'mw':                    'MW (Da)',
    'logp':                  'LogP',
    'hbd':                   'HBD',
    'hba':                   'HBA',
    'rotb':                  'Rot. Bonds',
    'tpsa':                  'TPSA (Ų)',
    'ro5_pass':              'Ro5 Pass',
    'ro5_violations':        'Ro5\nViolations',
    'enamine_price_usd_mg':  'Price\n(USD/mg)',
    'enamine_availability':  'Availability',
    'enamine_ship_days':     'Ship Days',
}
_COL_WIDTHS = {
    'substance_id': 18, 'smiles': 44, 'sa_score': 10, 'qed': 8,
    'mw': 9, 'logp': 8, 'hbd': 7, 'hba': 7, 'rotb': 10, 'tpsa': 10,
    'ro5_pass': 9, 'ro5_violations': 10,
    'enamine_price_usd_mg': 13, 'enamine_availability': 16, 'enamine_ship_days': 11,
}


def _ordered_cols(df: pd.DataFrame, include_enamine: bool) -> list[str]:
    base  = list(_COL_ORDER)
    extra = [c for c in df.columns if c not in base and c != 'mol_ok']
    insert = base.index('smiles') + 1
    ordered = base[:insert] + extra + base[insert:]
    ordered = [c for c in ordered if c in df.columns]
    if not include_enamine:
        ordered = [c for c in ordered if not c.startswith('enamine_')]
    return ordered


def _write_sheet(ws, df: pd.DataFrame, include_enamine: bool):
    import openpyxl
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
    from openpyxl.formatting.rule import ColorScaleRule

    cols = _ordered_cols(df, include_enamine)
    if df.empty:
        ws.cell(row=1, column=1, value='(no data)')
        return

    hdr_fill  = PatternFill('solid', fgColor='1F3864')
    hdr_font  = Font(bold=True, color='FFFFFF', size=10)
    thin      = Side(border_style='thin', color='CCCCCC')
    bdr       = Border(left=thin, right=thin, top=thin, bottom=thin)
    alt_fill  = PatternFill('solid', fgColor='EEF2F7')
    base_fill = PatternFill('solid', fgColor='FFFFFF')
    yes_fill  = PatternFill('solid', fgColor='C6EFCE')
    no_fill   = PatternFill('solid', fgColor='FFC7CE')

    # Header row
    for ci, col in enumerate(cols, 1):
        c = ws.cell(row=1, column=ci,
                    value=_COL_LABELS.get(col, col.replace('_', '\n')))
        c.fill = hdr_fill
        c.font = hdr_font
        c.border = bdr
        c.alignment = Alignment(horizontal='center', vertical='center',
                                wrap_text=True)
    ws.row_dimensions[1].height = 36

    # Data rows
    for ri, (_, row) in enumerate(df[cols].iterrows(), 2):
        bg = alt_fill if ri % 2 == 0 else base_fill
        for ci, col in enumerate(cols, 1):
            val = row[col]
            if hasattr(val, 'item'):
                val = val.item()
            c = ws.cell(row=ri, column=ci, value=val)
            c.border = bdr
            if col == 'ro5_pass':
                c.fill = yes_fill if val else no_fill
                c.alignment = Alignment(horizontal='center')
            elif col == 'smiles':
                c.font = Font(name='Courier New', size=8)
                c.alignment = Alignment(horizontal='left')
            elif col in ('sa_score', 'qed', 'mw', 'logp', 'hbd', 'hba',
                          'rotb', 'tpsa', 'ro5_violations',
                          'enamine_price_usd_mg', 'enamine_ship_days'):
                c.fill = bg
                c.alignment = Alignment(horizontal='right')
            else:
                c.fill = bg
                c.alignment = Alignment(horizontal='center')

    # Column widths
    for ci, col in enumerate(cols, 1):
        ws.column_dimensions[
            openpyxl.utils.get_column_letter(ci)
        ].width = _COL_WIDTHS.get(col, 14)

    # Colour scales on key numeric columns
    n = len(df)
    if n > 1:
        for col, start_c, end_c in [
            ('sa_score', '63BE7B', 'F8696B'),   # green=low (easy) → red=high (hard)
            ('qed',      'F8696B', '63BE7B'),   # red=low → green=high (drug-like)
        ]:
            if col in cols:
                letter = openpyxl.utils.get_column_letter(cols.index(col) + 1)
                rng = f'{letter}2:{letter}{n+1}'
                ws.conditional_formatting.add(
                    rng, ColorScaleRule(
                        start_type='min', start_color=start_c,
                        end_type='max',   end_color=end_c,
                    )
                )

    ws.freeze_panes = 'A2'


def write_excel(df: pd.DataFrame, out_path: str,
                include_enamine: bool, top_n: int):
    import openpyxl
    wb = openpyxl.Workbook()

    # Sheet 1 — All top-N hits (already sorted by score)
    ws1 = wb.active
    ws1.title = f'Top {top_n} Hits'
    _write_sheet(ws1, df, include_enamine)

    # Sheet 2 — Ro5-compliant subset
    if 'ro5_pass' in df.columns:
        ws2 = wb.create_sheet('Ro5 Pass')
        _write_sheet(ws2, df[df['ro5_pass'] == True], include_enamine)

    # Sheet 3 — Most synthetically tractable top-50 (SA ≤ 4)
    if 'sa_score' in df.columns:
        tractable = df[df['sa_score'] <= 4].head(50)
        ws3 = wb.create_sheet('Best Tractable (SA≤4)')
        _write_sheet(ws3, tractable, include_enamine)

    wb.save(out_path)
    print(f"  Excel → {out_path}")


# ── Main ───────────────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument('--input',      '-i', required=True,
                    help='Docking predictions CSV (requires: smiles, substance_id, score)')
    ap.add_argument('--output',     '-o', required=True,
                    help='Output .xlsx path')
    ap.add_argument('--top-n',      '-n', type=int, default=200,
                    help='Number of top hits to analyse (default: 200)')
    ap.add_argument('--enamine',    action='store_true',
                    help='Query ENAMINE Store API for pricing / availability')
    ap.add_argument('--score-col',  default=None,
                    help='Docking score column name (auto-detected if omitted)')
    ap.add_argument('--smiles-col', default='smiles',
                    help='SMILES column name (default: smiles)')
    ap.add_argument('--id-col',     default='substance_id',
                    help='Catalogue ID column name (default: substance_id)')
    args = ap.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    # ── Load ──────────────────────────────────────────────────────────────────
    df = pd.read_csv(args.input)

    # Tolerate common column-name variants
    rename = {}
    if args.smiles_col not in df.columns and 'SMILES' in df.columns:
        rename['SMILES'] = 'smiles'
        args.smiles_col = 'smiles'
    if args.id_col not in df.columns and 'Substance ID' in df.columns:
        rename['Substance ID'] = 'substance_id'
        args.id_col = 'substance_id'
    if rename:
        df = df.rename(columns=rename)

    print(f"Loaded {len(df):,} compounds  ←  {args.input}")

    # ── Detect & sort by docking score ───────────────────────────────────────
    score_col = _find_score_col(df, args.score_col)
    if score_col:
        df = df.sort_values(score_col, ascending=True)
        print(f"Sorted by '{score_col}' (ascending — most negative first)")
    else:
        print("[WARN] No docking-score column detected.  "
              "Specify one with --score-col.  Order is preserved as-is.")

    # ── Select top-N ─────────────────────────────────────────────────────────
    n_total = len(df)
    top_n   = min(args.top_n, n_total)
    df = df.head(top_n).reset_index(drop=True)
    print(f"Selected top {top_n} of {n_total:,} compounds")

    # ── Compute properties ────────────────────────────────────────────────────
    print("Computing SA Score, QED, Lipinski Ro5 ...")
    prop_df = pd.DataFrame(
        [calc_props(s) for s in df[args.smiles_col]],
        index=df.index,
    )
    df = pd.concat([df, prop_df], axis=1)

    n_fail = (~prop_df['mol_ok']).sum()
    if n_fail:
        print(f"  [WARN] {n_fail} unparseable SMILES — scores set to NaN")

    # ── ENAMINE pricing ───────────────────────────────────────────────────────
    if args.enamine:
        est_min = top_n * (_THROTTLE_S + 0.1) / 60
        print(f"\nQuerying ENAMINE API for {top_n} compounds (~{est_min:.1f} min) ...")
        enamine_rows = []
        for idx, (_, row) in enumerate(df.iterrows()):
            enamine_rows.append(lookup_enamine(str(row[args.id_col])))
            time.sleep(_THROTTLE_S)
            if (idx + 1) % 50 == 0:
                print(f"  {idx+1}/{top_n}")
        df = pd.concat([df, pd.DataFrame(enamine_rows, index=df.index)], axis=1)

    # ── Summary ───────────────────────────────────────────────────────────────
    print("\n── Property summary ──────────────────────────────────")
    if score_col and score_col in df.columns:
        s = df[score_col].dropna()
        print(f"  {score_col:<12}  best={s.min():.2f}  "
              f"worst={s.max():.2f}  mean={s.mean():.2f}")
    for col, lbl in [('sa_score', 'SA Score'), ('qed', 'QED'),
                      ('mw', 'MW (Da)'), ('logp', 'LogP')]:
        s = df[col].dropna()
        if len(s):
            print(f"  {lbl:<12}  mean={s.mean():.2f}  "
                  f"min={s.min():.2f}  max={s.max():.2f}  "
                  f"median={s.median():.2f}")
    if 'ro5_pass' in df.columns:
        n = df['ro5_pass'].sum()
        print(f"\n  Ro5 pass     : {n}/{top_n}  ({100*n/top_n:.1f}%)")
    if 'sa_score' in df.columns:
        easy = (df['sa_score'] <= 4).sum()
        print(f"  SA Score ≤ 4 : {easy}/{top_n}  ({100*easy/top_n:.1f}%)")
    if args.enamine and 'enamine_price_usd_mg' in df.columns:
        found = df['enamine_price_usd_mg'].notna().sum()
        print(f"  ENAMINE found: {found}/{top_n}")

    # ── Write outputs ─────────────────────────────────────────────────────────
    print(f"\nWriting outputs ...")
    write_excel(df, args.output, include_enamine=args.enamine, top_n=top_n)

    csv_out = args.output.replace('.xlsx', '.csv')
    df.drop(columns=['mol_ok'], errors='ignore').to_csv(csv_out, index=False)
    print(f"  CSV   → {csv_out}")
    print(f"\nDone.")


if __name__ == '__main__':
    main()
