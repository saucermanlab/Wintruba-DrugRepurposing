# Mechanistic subnetwork analysis for lithium (GSK3B inhibition).
# Written by Kaitlyn Wintruba
# Created: 06/10/2025
#
# 1) Simulates lithium as GSK3B knockdown (Ymax = 0) -> change in activity (CiA) of every node (Fig 3A)
# 2) In the presence of lithium, knocks down every node in turn -> CiA of every node (Fig 3B uses the
#    DNAreplication row: nodes whose knockdown modulates lithium-induced DNA replication)
# The intersection of (1) and (2) defines the mechanistic subnetwork (Fig 3C,D).
#
# Output: outputs/fig3/lithium_subnetwork_df.xlsx. Columns are mapped onto node colors in Cytoscape
# (model/CMProliferationNetwork_lithium.cys) to draw Fig 3A, 3B, and 3D.

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'model'))
from netflux import NetfluxModel  # noqa: E402

MODEL_XLSX = ROOT / 'model' / 'CMProliferationModel_KLW.xlsx'
OUT = ROOT / 'outputs' / 'fig3'
OUT.mkdir(parents=True, exist_ok=True)

DRUG, TARGET = 'lithium', 'GSK3B'
T_END = 50

m = NetfluxModel.from_xlsx(MODEL_XLSX)
nodes = list(m.species.index)

# Baseline, then drug (target knockdown). NOTE: integrate() continues from the previous end state.
t_base, y_base = m.integrate(T_END)
m.species.loc[TARGET, 'ymax'] = 0
t_drug, y_drug = m.integrate(T_END)

df = pd.DataFrame({'Species': nodes,
                   f'{DRUG} KD CiA': y_drug[:, -1] - y_base[:, -1],
                   f'{DRUG} KD FC': y_drug[:, -1] / y_base[:, -1]})

# Knock down each node in the presence of the drug; CiA relative to drug alone
sens = pd.DataFrame(np.zeros((len(nodes), len(nodes))), index=nodes, columns=nodes)
for i, node in enumerate(nodes):
    print(f'Knockdown {i + 1} of {len(nodes)}')
    m.species.loc[node, 'ymax'] = 0
    t_kd, y_kd = m.integrate(T_END)
    m.reset_parameters()
    m.species.loc[TARGET, 'ymax'] = 0
    sens.iloc[:, i] = y_kd[:, -1] - y_drug[:, -1]

# rows = knocked-down node, columns = measured node
sens_T = sens.T.add_prefix('CiA ').add_suffix(' with species KD')
sens_T.index.name = 'ID'
merged = df.merge(sens_T, left_on='Species', right_index=True)
merged.to_excel(OUT / f'{DRUG}_subnetwork_df.xlsx', index=False)
print(f'Wrote {OUT / f"{DRUG}_subnetwork_df.xlsx"}')
