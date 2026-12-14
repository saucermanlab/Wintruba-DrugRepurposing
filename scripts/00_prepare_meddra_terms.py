# Builds the MedDRA study-term table and trims the AERSMine count exports used by
# fig5_SF6_pharmacovigilance.py.
# Written by Kaitlyn Wintruba
#
# Term sets (MedDRA v24.0 export):
#   congenital_heart_disease   = every PT under HLGT "Cardiac and vascular disorders congenital"
#                                (all SOCs, i.e. its primary location in "Congenital, familial and
#                                genetic disorders"), excluding its three blood-vessel-only HLTs
#                                (arterial, venous, vascular anomalies) and the nonspecific PT
#                                "Heart disease congenital" -> 90 heart PTs
#   adult_intrinsic_myocardial = every PT under HLTs "Cardiomyopathies" and "Myocardial disorders NEC"
#                                (SOC "Cardiac disorders"), minus the congenital septal defect PTs
#                                (those PTs belong to the CHD set)
# Then each AERSMine count export is trimmed to the "Unique Patients:" row + the study PTs.
#
# MedDRA is licensed (MSSO); only the study terms (no codes, no LLTs) are redistributed.
# Inputs (NOT included in this repository):
#   data/meddra/MEDDRA.xlsx                         (sheets _ID2NAME, _ID2HIERARCHY, _BROADER)
#   data/faers_raw/AERS_<drug>_counts_20260611.csv  (full AERSMine exports; drug = all, lithium,
#                                                    valproic_acid, carbamazepine, lamotrigine)
# Outputs:
#   data/faers/MedDRA_study_terms.csv
#   data/faers/AERS_<drug>_counts_20260611.csv      (trimmed)

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MEDDRA_XLSX = ROOT / 'data' / 'meddra' / 'MEDDRA.xlsx'
RAW_DIR = ROOT / 'data' / 'faers_raw'
OUT_DIR = ROOT / 'data' / 'faers'
COUNT_FILES = [f'AERS_{d}_counts_20260611.csv'
               for d in ['all', 'lithium', 'valproic_acid', 'carbamazepine', 'lamotrigine']]

CHD_HLGT = 'cardiac and vascular disorders congenital'
CHD_EXCLUDED_HLTS = {'arterial disorders congenital', 'vascular anomalies congenital nec',
                     'venous disorders congenital'}  # blood-vessel-only subgroups (not heart defects)
CHD_EXCLUDED_PTS = {'heart disease congenital'}  # nonspecific term (filed in HLT "Cardiac disorders congenital NEC")
ADULT_HLTS = {'cardiomyopathies', 'myocardial disorders nec'}
CONGENITAL_SEPTAL_PTS = {'atrial septal defect', 'ventricular septal defect', 'atrioventricular septal defect',
                         'cardiac septal defect'}

# %% MedDRA hierarchy: parent -> children, ID -> name / level
sheets = pd.read_excel(MEDDRA_XLSX, sheet_name=None)
name = {k: str(v).strip().lower() for k, v in zip(sheets['_ID2NAME']['Number'], sheets['_ID2NAME']['Name'])}
level = dict(zip(sheets['_ID2HIERARCHY']['ID'], sheets['_ID2HIERARCHY']['HIERARCHY']))  # 'HGLT' = HLGT
children = sheets['_BROADER'].groupby('BROADER ID')['ID'].apply(set).to_dict()
by_name = {}
for i, n in name.items():
    by_name.setdefault((n, level.get(i)), i)


def pts_under(group_id):
    """{PT name: HLT name} for every PT below an HLGT or HLT id."""
    out = {}
    hlts = [group_id] if level.get(group_id) == 'HLT' else \
        [c for c in children.get(group_id, ()) if level.get(c) == 'HLT']
    for h in hlts:
        for p in children.get(h, ()):
            if level.get(p) == 'PT':
                out.setdefault(name[p], name[h])
    return out


# %% Study term sets
chd = {pt: hlt for pt, hlt in pts_under(by_name[(CHD_HLGT, 'HGLT')]).items()
       if hlt not in CHD_EXCLUDED_HLTS and pt not in CHD_EXCLUDED_PTS}
adult = {}
for h in ADULT_HLTS:
    adult.update(pts_under(by_name[(h, 'HLT')]))
adult = {pt: hlt for pt, hlt in adult.items() if pt not in CONGENITAL_SEPTAL_PTS}

terms = pd.concat([
    pd.DataFrame({'PT': list(chd), 'HLT': list(chd.values()), 'HLGT': CHD_HLGT, 'term_set': 'congenital_heart_disease'}),
    pd.DataFrame({'PT': list(adult), 'HLT': list(adult.values()), 'HLGT': 'myocardial disorders',
                  'term_set': 'adult_intrinsic_myocardial'}),
]).sort_values(['term_set', 'HLT', 'PT']).reset_index(drop=True)
terms.to_csv(OUT_DIR / 'MedDRA_study_terms.csv', index=False)
print(terms.groupby('term_set')['PT'].nunique())

# %% Trim AERSMine exports to the study PTs
keep = set(terms['PT'])
for fname in COUNT_FILES:
    d = pd.read_csv(RAW_DIR / fname)
    ae = d['Adverse Events'].str.strip().str.lower()
    d[(d['Adverse Events'] == 'Unique Patients:') | ae.isin(keep)].to_csv(OUT_DIR / fname, index=False)
    print(f'{fname}: kept {ae.isin(keep).sum()} study PTs')
