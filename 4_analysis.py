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
      ↓  sort by docking score, keep top-N         (--top-n, default 200)
  Top-N hits
      ↓  SA Score · QED · Lipinski Ro5 · RotB · TPSA
      ↓  PAINS filter · Brenk structural alerts
      ↓  Fsp3 · ring counts · stereocenters
  Scored hits
      ↓  (--enamine) ENAMINE Store REST API  → price / availability
  Excel workbook  (4 sheets: All Top-N, Ro5 Pass, MedChem Pass, Best Tractable)
  + flat CSV alongside the .xlsx

Computed columns
----------------
  Physicochemical
    sa_score        Ertl & Schuffenhauer 2009 (1–10, lower = easier to synthesize)
    qed             Bickerton et al. 2012 (0–1, higher = more drug-like)
    mw              Exact molecular weight (Da)
    logp            Wildman–Crippen LogP
    hbd / hba       H-bond donors / acceptors
    rotb            Rotatable bonds
    tpsa            Topological polar surface area (Ų)
    fsp3            Fraction sp3 carbons (>0.4 favours 3D character)
    num_rings       Total ring count
    num_arom_rings  Aromatic ring count
    num_stereo      Defined stereocenters

  Lipinski
    ro5_pass        True if 0 violations (MW≤500, LogP≤5, HBD≤5, HBA≤10)
    ro5_violations  Count of violated rules (0–4)

  Med chem filters
    pains_alert     True if compound matches a PAINS pattern
    pains_desc      Which PAINS rule(s) matched
    brenk_alert     True if compound matches a Brenk structural alert
    brenk_desc      Which Brenk rule(s) matched
                    NOTE for covalent campaigns: Brenk flags electrophilic warheads
                    (Michael acceptors, epoxides) which are DESIRED here — inspect
                    brenk_desc and discount alerts on the warhead itself.
    medchem_pass    True if no PAINS and no Brenk alerts (conservative composite)

  NIBR structural filter (--nibr flag, requires: pip install medchem)
    nibr_pass           True if NIBR severity is not SEVERE
    nibr_severity       ACCEPTABLE / MODERATE / SEVERE
    nibr_covalent_motif Number of covalent reactive motifs detected by NIBR
                        (vinyl sulfones, warheads Brenk can miss — KEY for covalent campaign)
    nibr_reasons        Semicolon-joined NIBR alert descriptions

  ENAMINE (--enamine flag)
    For single-catalog IDs (e.g. Z12345678):
      enamine_price_usd_mg   Cheapest price per mg in USD
      enamine_availability   Catalogue availability string
      enamine_ship_days      Estimated shipping days

    For combinatorial IDs in BB1::BB2_EBC-XXXXX format (enamine-builder output):
      bb1_id / bb2_id              Building block catalog IDs
      bb1_price_usd_mg             Cheapest $/mg for building block 1
      bb1_availability             Stock status for BB1 (In Stock / Make-on-demand / …)
      bb1_ship_days                Estimated ship days for BB1
      bb2_price_usd_mg             Same for building block 2
      bb2_availability             Stock status for BB2
      bb2_ship_days                Ship days for BB2
    Both BBs must be "In Stock" for fast procurement; "Make-on-demand" = weeks.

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

  # Add NIBR structural filter (catches warheads Brenk misses; needs medchem):
  #   pip install medchem
  python3 4_analysis.py \\
      --input   results/docking/predictions.csv \\
      --output  results/analysis/tgcpl_top200.xlsx \\
      --nibr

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
    from rdkit import Chem, RDConfig
    from rdkit.Chem import Descriptors, QED, rdMolDescriptors
    from rdkit.Chem import FilterCatalog
except ImportError:
    sys.exit(
        "[ERROR] RDKit not found.  Activate the conda environment:\n"
        "  source /nfs/turbo/umms-maom/ymanasa/miniconda3/etc/profile.d/conda.sh\n"
        "  conda activate boltz_analysis_env"
    )

# ── medchem / NIBR (optional) ─────────────────────────────────────────────────
def _load_nibr():
    """Return mc.structural.NIBRFilters() instance, or None if medchem not installed."""
    try:
        import medchem as mc
        return mc.structural.NIBRFilters()
    except Exception:
        return None

_nibr_filter = None  # loaded lazily when --nibr is used

# ── SA Score loader ────────────────────────────────────────────────────────────
def _load_sascorer():
    """Try three common install locations for the RDKit SA Score contrib module."""
    for attempt in [
        lambda: __import__('rdkit.Contrib.SA_Score.sascorer', fromlist=['sascorer']),
        lambda: (
            sys.path.append(
                os.path.join(RDConfig.RDContribDir, 'SA_Score')
            ),
            __import__('sascorer'),
        )[1],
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

# ── Med chem filter catalogs ──────────────────────────────────────────────────
def _build_catalogs():
    FC = FilterCatalog.FilterCatalogParams.FilterCatalogs
    pp = FilterCatalog.FilterCatalogParams()
    pp.AddCatalog(FC.PAINS_A)
    pp.AddCatalog(FC.PAINS_B)
    pp.AddCatalog(FC.PAINS_C)
    fc_pains = FilterCatalog.FilterCatalog(pp)

    bp = FilterCatalog.FilterCatalogParams()
    bp.AddCatalog(FC.BRENK)
    fc_brenk = FilterCatalog.FilterCatalog(bp)

    return fc_pains, fc_brenk

_fc_pains, _fc_brenk = _build_catalogs()


def _catalog_descriptions(fc, mol) -> str:
    """Return semicolon-joined descriptions of all matching rules."""
    matches = fc.GetMatches(mol)
    return '; '.join(m.GetDescription() for m in matches) if matches else ''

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
    fsp3=float('nan'), num_rings=float('nan'),
    num_arom_rings=float('nan'), num_stereo=float('nan'),
    ro5_pass=None, ro5_violations=float('nan'),
    pains_alert=None, pains_desc='',
    brenk_alert=None, brenk_desc='',
    medchem_pass=None,
    mol_ok=False,
)

def calc_props(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return _EMPTY.copy()

    # Physicochemical
    mw   = Descriptors.ExactMolWt(mol)
    logp = Descriptors.MolLogP(mol)
    hbd  = rdMolDescriptors.CalcNumHBD(mol)
    hba  = rdMolDescriptors.CalcNumHBA(mol)
    rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)
    nrings     = rdMolDescriptors.CalcNumRings(mol)
    narom      = rdMolDescriptors.CalcNumAromaticRings(mol)
    nstereo    = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
    viols = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)

    # QED
    qed_val = float('nan')
    try:
        qed_val = QED.qed(mol)
    except Exception:
        pass

    # SA Score
    sa_val = float('nan')
    if _sascorer:
        try:
            sa_val = _sascorer.calculateScore(mol)
        except Exception:
            pass

    # Med chem filters
    pains_desc = _catalog_descriptions(_fc_pains, mol)
    brenk_desc = _catalog_descriptions(_fc_brenk, mol)
    pains_alert = bool(pains_desc)
    brenk_alert = bool(brenk_desc)
    medchem_pass = not pains_alert and not brenk_alert

    return dict(
        sa_score=round(sa_val, 3),
        qed=round(qed_val, 3),
        mw=round(mw, 2),
        logp=round(logp, 3),
        hbd=int(hbd), hba=int(hba),
        rotb=int(rotb), tpsa=round(tpsa, 2),
        fsp3=round(fsp3, 3),
        num_rings=int(nrings),
        num_arom_rings=int(narom),
        num_stereo=int(nstereo),
        ro5_pass=(viols == 0),
        ro5_violations=viols,
        pains_alert=pains_alert, pains_desc=pains_desc,
        brenk_alert=brenk_alert, brenk_desc=brenk_desc,
        medchem_pass=medchem_pass,
        mol_ok=True,
    )

# ── NIBR structural filter ─────────────────────────────────────────────────────
_NIBR_EMPTY = dict(
    nibr_pass=None,
    nibr_severity='',
    nibr_covalent_motif=float('nan'),
    nibr_reasons='',
)

def calc_nibr(df: pd.DataFrame, smiles_col: str) -> pd.DataFrame:
    """
    Run NIBR structural filter on the SMILES column.
    Returns a DataFrame with nibr_* columns aligned to df.index.

    NIBR catches reactive/undesirable groups that Brenk misses (e.g. vinyl
    sulfones) and also reports n_covalent_motif — the number of covalent
    warhead motifs per compound.  Critical context for a covalent campaign:
    n_covalent_motif > 0 is EXPECTED and DESIRED; use nibr_severity to
    distinguish intentional warheads (ACCEPTABLE/MODERATE) from genuinely
    toxic alerts (SEVERE).
    """
    global _nibr_filter
    if _nibr_filter is None:
        _nibr_filter = _load_nibr()
    if _nibr_filter is None:
        print(
            "[WARN] medchem not installed — NIBR columns will be empty.\n"
            "       Fix: pip install medchem"
        )
        return pd.DataFrame([_NIBR_EMPTY.copy() for _ in range(len(df))],
                            index=df.index)

    mols = [Chem.MolFromSmiles(str(s)) for s in df[smiles_col]]
    result = _nibr_filter(mols=mols, keep_details=True)

    rows = []
    for _, r in result.iterrows():
        sev = str(r.get('severity', '') or '')
        reasons_raw = r.get('reasons', '') or ''
        if isinstance(reasons_raw, list):
            reasons_str = '; '.join(str(x) for x in reasons_raw if x)
        else:
            reasons_str = str(reasons_raw)
        n_cov = r.get('n_covalent_motif', float('nan'))
        try:
            n_cov = int(n_cov) if n_cov == n_cov else float('nan')
        except (TypeError, ValueError):
            n_cov = float('nan')
        rows.append(dict(
            nibr_pass=(sev != 'SEVERE'),
            nibr_severity=sev,
            nibr_covalent_motif=n_cov,
            nibr_reasons=reasons_str,
        ))

    return pd.DataFrame(rows, index=df.index)

# ── ENAMINE REST API ───────────────────────────────────────────────────────────
_ENAMINE_BASE = "https://new.enaminestore.com/api/v1/catalog"
_ENAMINE_HDR  = {
    "Accept": "application/json",
    "User-Agent": (
        "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
        "AppleWebKit/537.36 (KHTML, like Gecko) "
        "Chrome/120.0.0.0 Safari/537.36"
    ),
}
_THROTTLE_S  = 2.0   # API recommends generous spacing

# All possible ENAMINE output keys — NaN/None for whichever format doesn't apply
_ENAMINE_SINGLE_KEYS = ('enamine_price_usd_mg', 'enamine_availability', 'enamine_ship_days')
_ENAMINE_BB_KEYS = (
    'bb1_id', 'bb1_price_usd_mg', 'bb1_availability', 'bb1_ship_days',
    'bb2_id', 'bb2_price_usd_mg', 'bb2_availability', 'bb2_ship_days',
)
_ENAMINE_EMPTY_SINGLE = {k: None for k in _ENAMINE_SINGLE_KEYS}
_ENAMINE_EMPTY_BB     = {k: None for k in _ENAMINE_BB_KEYS}


def _is_combinatorial(substance_id: str) -> bool:
    """True for BB1::BB2_EBC-XXXXX style combinatorial compound IDs."""
    return '::' in substance_id


def _parse_bb_ids(substance_id: str) -> tuple[str, str]:
    """Split 'BB1::BB2_EBC-XXXXX' → ('BB1', 'BB2')."""
    parts = substance_id.split('::')
    bb1 = parts[0].strip()
    bb2_raw = parts[1] if len(parts) > 1 else ''
    bb2 = bb2_raw.split('_EBC')[0].strip()
    return bb1, bb2


def _cheapest_per_mg(samples: list) -> "float | None":
    """ENAMINE /price API: each sample has amount, measure (mg/g/kg), price."""
    best = None
    for s in samples:
        amt     = s.get('amount', 0) or 0
        measure = (s.get('measure') or 'mg').lower()
        cost    = s.get('price',  0) or 0
        if not amt or not cost:
            continue
        if measure == 'mg':
            ppm = cost / amt
        elif measure == 'g':
            ppm = cost / (amt * 1_000)
        elif measure == 'kg':
            ppm = cost / (amt * 1_000_000)
        else:
            continue
        if best is None or ppm < best:
            best = ppm
    return round(best, 4) if best else None


def _cat_for_id(catalog_id: str) -> str:
    cid = catalog_id.upper()
    if cid.startswith('BBV-') or cid.startswith('EN300-'):
        return 'BB'
    if cid.startswith('EBC-'):
        return 'EBC'
    return 'SCR' 


def _query_one(catalog_id: str, retries: int = 3):
    """
    Query new.enaminestore.com /api/v1/catalog/price.
    Params: id=<id>&cat=<BB|SCR|EBC>&cur=USD
    Returns dict(price_usd_mg, availability, ship_days) or None.
    """
    cat = _cat_for_id(catalog_id)
    url = _ENAMINE_BASE + "/price"
    params = {"id": catalog_id, "cat": cat, "cur": "USD"}
    for attempt in range(retries):
        try:
            time.sleep(_THROTTLE_S)
            r = requests.get(url, params=params, headers=_ENAMINE_HDR, timeout=15)
            if r.status_code == 429:
                time.sleep(5 * (attempt + 1))
                continue
            if r.status_code != 200 or not r.text.strip():
                return None
            data = r.json()
            samples = data.get("samples", [])
            price = _cheapest_per_mg(samples)
            availability = "In Stock" if samples else "Not available"
            return {
                "price_usd_mg": price,
                "availability":  availability,
                "ship_days":     None,
            }
        except requests.RequestException as exc:
            if attempt == retries - 1:
                print(f"  [WARN] ENAMINE API ({catalog_id}): {exc}")
            else:
                time.sleep(2)
    return None

def lookup_enamine(substance_id: str) -> dict:
    """
    Look up ENAMINE pricing for a compound.

    Detects ID format automatically:
      - Single catalog ID (e.g. Z12345678, EN300-202371):
        Returns enamine_price_usd_mg / enamine_availability / enamine_ship_days.
      - Combinatorial ID (e.g. BBV-123::BBV-456_EBC-03178):
        Splits into BB1 and BB2, queries each separately.
        Returns bb1_id / bb1_price_usd_mg / bb1_availability / bb1_ship_days
               + bb2_id / bb2_price_usd_mg / bb2_availability / bb2_ship_days.
    Both output shapes include NaN placeholders for the other format's columns
    so the DataFrame schema stays consistent within a run.
    """
    if _is_combinatorial(substance_id):
        bb1_id, bb2_id = _parse_bb_ids(substance_id)
        out = {**_ENAMINE_EMPTY_SINGLE, **_ENAMINE_EMPTY_BB}
        out['bb1_id'] = bb1_id
        out['bb2_id'] = bb2_id
        time.sleep(_THROTTLE_S)
        r1 = _query_one(bb1_id)
        if r1:
            out['bb1_price_usd_mg']  = r1['price_usd_mg']
            out['bb1_availability']  = r1['availability']
            out['bb1_ship_days']     = r1['ship_days']
        time.sleep(_THROTTLE_S)
        r2 = _query_one(bb2_id)
        if r2:
            out['bb2_price_usd_mg']  = r2['price_usd_mg']
            out['bb2_availability']  = r2['availability']
            out['bb2_ship_days']     = r2['ship_days']
        return out
    else:
        out = {**_ENAMINE_EMPTY_SINGLE, **_ENAMINE_EMPTY_BB}
        time.sleep(_THROTTLE_S)
        r = _query_one(substance_id)
        if r:
            out['enamine_price_usd_mg'] = r['price_usd_mg']
            out['enamine_availability'] = r['availability']
            out['enamine_ship_days']    = r['ship_days']
        return out

# ── Excel output ───────────────────────────────────────────────────────────────
_COL_ORDER = [
    'substance_id', 'smiles',
    # extra columns from input (docking score, cluster, etc.) inserted here
    'sa_score', 'qed', 'fsp3',
    'mw', 'logp', 'hbd', 'hba', 'rotb', 'tpsa',
    'num_rings', 'num_arom_rings', 'num_stereo',
    'ro5_pass', 'ro5_violations',
    'pains_alert', 'pains_desc',
    'brenk_alert', 'brenk_desc',
    'medchem_pass',
    'nibr_pass', 'nibr_severity', 'nibr_covalent_motif', 'nibr_reasons',
    'enamine_price_usd_mg', 'enamine_availability', 'enamine_ship_days',
    'bb1_id', 'bb1_price_usd_mg', 'bb1_availability', 'bb1_ship_days',
    'bb2_id', 'bb2_price_usd_mg', 'bb2_availability', 'bb2_ship_days',
]
_COL_LABELS = {
    'substance_id':          'Catalog ID',
    'smiles':                'SMILES',
    'sa_score':              'SA Score\n(1–10)',
    'qed':                   'QED\n(0–1)',
    'fsp3':                  'Fsp3',
    'mw':                    'MW (Da)',
    'logp':                  'LogP',
    'hbd':                   'HBD',
    'hba':                   'HBA',
    'rotb':                  'Rot. Bonds',
    'tpsa':                  'TPSA (Ų)',
    'num_rings':             'Rings',
    'num_arom_rings':        'Arom.\nRings',
    'num_stereo':            'Stereo\nCenters',
    'ro5_pass':              'Ro5 Pass',
    'ro5_violations':        'Ro5\nViolations',
    'pains_alert':           'PAINS\nAlert',
    'pains_desc':            'PAINS Description',
    'brenk_alert':           'Brenk\nAlert',
    'brenk_desc':            'Brenk Description\n(⚠ warheads expected for covalent)',
    'medchem_pass':          'MedChem\nPass',
    'nibr_pass':             'NIBR\nPass',
    'nibr_severity':         'NIBR\nSeverity',
    'nibr_covalent_motif':   'Covalent\nMotifs (NIBR)',
    'nibr_reasons':          'NIBR Reasons\n(⚠ covalent motifs DESIRED here)',
    'enamine_price_usd_mg':  'Price\n(USD/mg)',
    'enamine_availability':  'Availability',
    'enamine_ship_days':     'Ship Days',
    'bb1_id':                'BB1 Catalog ID',
    'bb1_price_usd_mg':      'BB1 Price\n(USD/mg)',
    'bb1_availability':      'BB1 Availability',
    'bb1_ship_days':         'BB1 Ship Days',
    'bb2_id':                'BB2 Catalog ID',
    'bb2_price_usd_mg':      'BB2 Price\n(USD/mg)',
    'bb2_availability':      'BB2 Availability',
    'bb2_ship_days':         'BB2 Ship Days',
}
_COL_WIDTHS = {
    'substance_id': 18, 'smiles': 44,
    'sa_score': 10, 'qed': 8, 'fsp3': 7,
    'mw': 9, 'logp': 8, 'hbd': 7, 'hba': 7, 'rotb': 10, 'tpsa': 10,
    'num_rings': 7, 'num_arom_rings': 8, 'num_stereo': 9,
    'ro5_pass': 9, 'ro5_violations': 10,
    'pains_alert': 9, 'pains_desc': 28,
    'brenk_alert': 9, 'brenk_desc': 32,
    'medchem_pass': 10,
    'nibr_pass': 9, 'nibr_severity': 11, 'nibr_covalent_motif': 13, 'nibr_reasons': 34,
    'enamine_price_usd_mg': 13, 'enamine_availability': 16, 'enamine_ship_days': 11,
    'bb1_id': 16, 'bb1_price_usd_mg': 13, 'bb1_availability': 16, 'bb1_ship_days': 11,
    'bb2_id': 16, 'bb2_price_usd_mg': 13, 'bb2_availability': 16, 'bb2_ship_days': 11,
}


def _ordered_cols(df: pd.DataFrame, include_enamine: bool,
                  include_nibr: bool = False) -> list[str]:
    base  = list(_COL_ORDER)
    extra = [c for c in df.columns if c not in base and c != 'mol_ok']
    insert = base.index('smiles') + 1
    ordered = base[:insert] + extra + base[insert:]
    ordered = [c for c in ordered if c in df.columns]
    if not include_enamine:
        ordered = [c for c in ordered if not c.startswith('enamine_')]
    if not include_nibr:
        ordered = [c for c in ordered if not c.startswith('nibr_')]
    return ordered


def _write_sheet(ws, df: pd.DataFrame, include_enamine: bool,
                 include_nibr: bool = False):
    import openpyxl
    from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
    from openpyxl.formatting.rule import ColorScaleRule

    cols = _ordered_cols(df, include_enamine, include_nibr)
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
    warn_fill = PatternFill('solid', fgColor='FFEB9C')

    for ci, col in enumerate(cols, 1):
        c = ws.cell(row=1, column=ci,
                    value=_COL_LABELS.get(col, col.replace('_', '\n')))
        c.fill = hdr_fill
        c.font = hdr_font
        c.border = bdr
        c.alignment = Alignment(horizontal='center', vertical='center',
                                wrap_text=True)
    ws.row_dimensions[1].height = 42

    for ri, (_, row) in enumerate(df[cols].iterrows(), 2):
        bg = alt_fill if ri % 2 == 0 else base_fill
        for ci, col in enumerate(cols, 1):
            val = row[col]
            if hasattr(val, 'item'):
                val = val.item()
            c = ws.cell(row=ri, column=ci, value=val)
            c.border = bdr

            if col in ('ro5_pass', 'medchem_pass', 'nibr_pass'):
                c.fill = yes_fill if val else no_fill
                c.alignment = Alignment(horizontal='center')
            elif col == 'nibr_severity':
                sev_color = {
                    'SEVERE': 'FFC7CE',
                    'MODERATE': 'FFEB9C',
                    'ACCEPTABLE': 'C6EFCE',
                }.get(str(val).upper(), 'FFFFFF')
                c.fill = PatternFill('solid', fgColor=sev_color)
                c.alignment = Alignment(horizontal='center')
            elif col == 'nibr_covalent_motif':
                # Highlight non-zero covalent motif count in amber (expected/desired)
                try:
                    cov = int(val)
                    c.fill = PatternFill('solid', fgColor='FFD966') if cov > 0 else bg
                except (TypeError, ValueError):
                    c.fill = bg
                c.alignment = Alignment(horizontal='right')
            elif col == 'nibr_reasons':
                c.font = Font(size=8, color='8B0000' if val else '666666')
                c.alignment = Alignment(horizontal='left', wrap_text=True)
                c.fill = bg
            elif col in ('pains_alert', 'brenk_alert'):
                c.fill = warn_fill if val else bg
                c.alignment = Alignment(horizontal='center')
            elif col in ('pains_desc', 'brenk_desc'):
                c.font = Font(size=8, color='8B0000' if val else '666666')
                c.alignment = Alignment(horizontal='left', wrap_text=True)
                c.fill = bg
            elif col == 'smiles':
                c.font = Font(name='Courier New', size=8)
                c.alignment = Alignment(horizontal='left')
                c.fill = bg
            elif col in ('sa_score', 'qed', 'fsp3', 'mw', 'logp', 'hbd', 'hba',
                          'rotb', 'tpsa', 'num_rings', 'num_arom_rings',
                          'num_stereo', 'ro5_violations',
                          'enamine_price_usd_mg', 'enamine_ship_days'):
                c.alignment = Alignment(horizontal='right')
                c.fill = bg
            else:
                c.fill = bg
                c.alignment = Alignment(horizontal='center')

    for ci, col in enumerate(cols, 1):
        ws.column_dimensions[
            openpyxl.utils.get_column_letter(ci)
        ].width = _COL_WIDTHS.get(col, 14)

    n = len(df)
    if n > 1:
        for col, start_c, end_c in [
            ('sa_score', '63BE7B', 'F8696B'),   # green=low (easy) → red=high
            ('qed',      'F8696B', '63BE7B'),   # red=low → green=high (drug-like)
            ('fsp3',     'F8696B', '63BE7B'),   # red=low → green=high (3D char)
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
                include_enamine: bool, top_n: int, include_nibr: bool = False):
    import openpyxl
    wb = openpyxl.Workbook()

    kw = dict(include_enamine=include_enamine, include_nibr=include_nibr)

    # Sheet 1: All top-N (sorted by docking score)
    ws1 = wb.active
    ws1.title = f'Top {top_n} Hits'
    _write_sheet(ws1, df, **kw)

    # Sheet 2: Ro5-compliant subset
    if 'ro5_pass' in df.columns:
        ws2 = wb.create_sheet('Ro5 Pass')
        _write_sheet(ws2, df[df['ro5_pass'] == True], **kw)

    # Sheet 3: MedChem pass (no PAINS, no Brenk)
    if 'medchem_pass' in df.columns:
        ws3 = wb.create_sheet('MedChem Pass')
        mc_df = df[df['medchem_pass'] == True]
        _write_sheet(ws3, mc_df, **kw)

    # Sheet 4: Most synthetically tractable top-50 (SA ≤ 4, MedChem pass)
    if 'sa_score' in df.columns:
        tractable = df[
            (df['sa_score'] <= 4) &
            (df.get('medchem_pass', pd.Series([True] * len(df), index=df.index)) == True)
        ].head(50)
        ws4 = wb.create_sheet('Best Tractable (SA≤4)')
        _write_sheet(ws4, tractable, **kw)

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
    ap.add_argument('--nibr',       action='store_true',
                    help='Run NIBR structural filter (requires: pip install medchem); '
                         'adds nibr_pass, nibr_severity, nibr_covalent_motif, nibr_reasons columns. '
                         'nibr_covalent_motif counts warhead motifs — non-zero is EXPECTED '
                         'and DESIRED for a covalent campaign.')
    ap.add_argument('--score-col',  default=None,
                    help='Docking score column name (auto-detected if omitted)')
    ap.add_argument('--smiles-col', default='smiles',
                    help='SMILES column name (default: smiles)')
    ap.add_argument('--smiles-file', default=None,
                    help='CSV with substance_id+smiles columns to join when main CSV lacks SMILES')
    ap.add_argument('--id-col',     default='substance_id',
                    help='Catalogue ID column name (default: substance_id)')
    args = ap.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    # ── Load ──────────────────────────────────────────────────────────────────
    df = pd.read_csv(args.input)

    rename = {}
    if args.smiles_col not in df.columns and 'SMILES' in df.columns:
        rename['SMILES'] = 'smiles';  args.smiles_col = 'smiles'
    if args.id_col not in df.columns and 'Substance ID' in df.columns:
        rename['Substance ID'] = 'substance_id';  args.id_col = 'substance_id'
    if rename:
        df = df.rename(columns=rename)

    # ── Optional SMILES join ──────────────────────────────────────────────────
    if args.smiles_col not in df.columns and args.smiles_file:
        smi_df = pd.read_csv(args.smiles_file)
        # normalise column names (accept 'SMILES', 'smiles', etc.)
        smi_rename = {}
        if 'SMILES' in smi_df.columns and 'smiles' not in smi_df.columns:
            smi_rename['SMILES'] = 'smiles'
        if 'Substance ID' in smi_df.columns and 'substance_id' not in smi_df.columns:
            smi_rename['Substance ID'] = 'substance_id'
        if smi_rename:
            smi_df = smi_df.rename(columns=smi_rename)
        df = df.merge(
            smi_df[['substance_id', 'smiles']].drop_duplicates('substance_id'),
            on='substance_id', how='left',
        )
        n_missing = df['smiles'].isna().sum()
        print(f"Joined SMILES from {args.smiles_file}  "
              f"({len(df)-n_missing:,} matched, {n_missing:,} unmatched)")
        args.smiles_col = 'smiles'
    elif args.smiles_col not in df.columns:
        ap.error(
            f"No SMILES column '{args.smiles_col}' found in input.  "
            "Pass --smiles-file <csv> (substance_id + smiles) to join structures in."
        )

    print(f"Loaded {len(df):,} compounds  ←  {args.input}")

    # ── Sort by docking score, select top-N ───────────────────────────────────
    score_col = _find_score_col(df, args.score_col)
    if score_col:
        df = df.sort_values(score_col, ascending=True)
        print(f"Sorted by '{score_col}' (ascending — most negative first)")
    else:
        print("[WARN] No docking-score column detected.  "
              "Specify one with --score-col.  Order preserved as-is.")

    n_total = len(df)
    top_n   = min(args.top_n, n_total)
    df = df.head(top_n).reset_index(drop=True)
    print(f"Selected top {top_n} of {n_total:,} compounds")

    # ── Compute properties + med chem filters ─────────────────────────────────
    print("Computing SA Score, QED, Lipinski Ro5, PAINS, Brenk ...")
    prop_df = pd.DataFrame(
        [calc_props(s) for s in df[args.smiles_col]],
        index=df.index,
    )
    df = pd.concat([df, prop_df], axis=1)

    n_fail = (~prop_df['mol_ok']).sum()
    if n_fail:
        print(f"  [WARN] {n_fail} unparseable SMILES — scores set to NaN")

    # ── NIBR structural filter ────────────────────────────────────────────────
    if args.nibr:
        print("Running NIBR structural filter (medchem) ...")
        nibr_df = calc_nibr(df, args.smiles_col)
        df = pd.concat([df, nibr_df], axis=1)
        if 'nibr_severity' in df.columns:
            sev_counts = df['nibr_severity'].value_counts()
            n_cov = (df['nibr_covalent_motif'].fillna(0) > 0).sum()
            print(f"  NIBR severity: {dict(sev_counts)}")
            print(f"  Covalent motif count > 0: {n_cov}/{top_n}  (warheads — expected for covalent campaign)")

    # ── ENAMINE pricing ───────────────────────────────────────────────────────
    if args.enamine:
        # Combinatorial IDs (BB1::BB2_EBC-XXXXX) need 2 API calls each
        first_id = str(df[args.id_col].iloc[0])
        is_comb  = _is_combinatorial(first_id)
        calls_per = 2 if is_comb else 1
        est_min = top_n * calls_per * (_THROTTLE_S + 0.1) / 60
        fmt = "combinatorial BB1::BB2" if is_comb else "single catalog ID"
        print(f"\nQuerying ENAMINE API for {top_n} compounds ({fmt}, ~{est_min:.1f} min) ...")
        enamine_rows = []
        for idx, (_, row) in enumerate(df.iterrows()):
            enamine_rows.append(lookup_enamine(str(row[args.id_col])))
            if (idx + 1) % 50 == 0:
                print(f"  {idx+1}/{top_n}")
        df = pd.concat([df, pd.DataFrame(enamine_rows, index=df.index)], axis=1)
        # Drop all-NaN columns (single cols when combinatorial, or BB cols when single)
        df = df.dropna(axis=1, how='all')

    # ── Summary ───────────────────────────────────────────────────────────────
    print("\n── Property summary ──────────────────────────────────")
    if score_col and score_col in df.columns:
        s = df[score_col].dropna()
        print(f"  {score_col:<14}  best={s.min():.2f}  worst={s.max():.2f}  mean={s.mean():.2f}")
    for col, lbl in [('sa_score','SA Score'), ('qed','QED'),
                      ('fsp3','Fsp3'), ('mw','MW (Da)'), ('logp','LogP')]:
        s = df[col].dropna()
        if len(s):
            print(f"  {lbl:<14}  mean={s.mean():.2f}  min={s.min():.2f}  max={s.max():.2f}")

    if 'ro5_pass' in df.columns:
        n = df['ro5_pass'].sum()
        print(f"\n  Ro5 pass       : {n}/{top_n}  ({100*n/top_n:.1f}%)")
    if 'sa_score' in df.columns:
        easy = (df['sa_score'] <= 4).sum()
        print(f"  SA Score ≤ 4   : {easy}/{top_n}  ({100*easy/top_n:.1f}%)")
    if 'pains_alert' in df.columns:
        p = df['pains_alert'].sum()
        print(f"  PAINS alerts   : {p}/{top_n}  ({100*p/top_n:.1f}%)")
    if 'brenk_alert' in df.columns:
        b = df['brenk_alert'].sum()
        print(f"  Brenk alerts   : {b}/{top_n}  ({100*b/top_n:.1f}%)  "
              f"(includes expected warhead alerts for covalent compounds)")
    if 'medchem_pass' in df.columns:
        m = df['medchem_pass'].sum()
        print(f"  MedChem pass   : {m}/{top_n}  ({100*m/top_n:.1f}%)")
    if args.nibr and 'nibr_pass' in df.columns:
        n_nibr = df['nibr_pass'].sum()
        n_sev  = (df['nibr_severity'] == 'SEVERE').sum()
        n_cov  = (df['nibr_covalent_motif'].fillna(0) > 0).sum()
        print(f"  NIBR pass      : {n_nibr}/{top_n}  ({100*n_nibr/top_n:.1f}%)")
        print(f"  NIBR SEVERE    : {n_sev}/{top_n}")
        print(f"  Covalent motifs: {n_cov}/{top_n}  (non-zero = warhead detected by NIBR)")
    if args.enamine:
        if 'enamine_price_usd_mg' in df.columns:
            found = df['enamine_price_usd_mg'].notna().sum()
            print(f"  ENAMINE found  : {found}/{top_n}")
        if 'bb1_availability' in df.columns:
            bb1_stock = (df['bb1_availability'].str.lower().str.contains('stock', na=False)).sum()
            bb2_stock = (df['bb2_availability'].str.lower().str.contains('stock', na=False)).sum()
            both_stock = (
                df['bb1_availability'].str.lower().str.contains('stock', na=False) &
                df['bb2_availability'].str.lower().str.contains('stock', na=False)
            ).sum()
            print(f"  BB1 in stock   : {bb1_stock}/{top_n}")
            print(f"  BB2 in stock   : {bb2_stock}/{top_n}")
            print(f"  Both BBs stock : {both_stock}/{top_n}  ← fast-procurement candidates")

    # ── Write outputs ─────────────────────────────────────────────────────────
    print(f"\nWriting outputs ...")
    write_excel(df, args.output, include_enamine=args.enamine,
                top_n=top_n, include_nibr=args.nibr)

    csv_out = args.output.replace('.xlsx', '.csv')
    df.drop(columns=['mol_ok'], errors='ignore').to_csv(csv_out, index=False)
    print(f"  CSV   → {csv_out}")
    print(f"\nDone.")


if __name__ == '__main__':
    main()
