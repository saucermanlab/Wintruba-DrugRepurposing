# Network-enabled drug repurposing identifies lithium to promote cardiomyocyte proliferation

Code and data for:

> Wintruba KL, *et al.* **Network-enabled drug repurposing identifies lithium to promote cardiomyocyte proliferation**. (preprint)

The repository contains a logic-based ODE network model of cardiomyocyte (CM) proliferation, a virtual
screen of DrugBank drugs that target the network, the analysis of the in vitro (neonatal rat CM) and
in vivo (mouse embryonic heart) lithium experiments, and a FAERS pharmacovigilance analysis of lithium and
congenital heart disease. Every code-generated figure panel can be rebuilt from the files here.

## Repository layout

```
model/      CM proliferation network model
            CMProliferationModel_KLW.xlsx          network (species, reactions, parameters)
            netflux.py                             Python Netflux model class (used by fig3_lithium_subnetwork.py)
            NetfluxODE.py, NetfluxODE_params.py    ODEs exported from Netflux
            modifyDrugODEs.py                      adds drug terms -> tempDrugODE.py, tempDrugODE_params.py
            *.cys                                  Cytoscape sessions used to draw the network panels (Fig 1B, 3, S2)
data/
  drugbank/ DrugBank v5.1.12 target and vocabulary tables; DrugsToSimulate.csv (curated drug list)
  in_vitro/ CellProfiler per-well and per-nucleus measurements (Exp 9/10: Fig 2; Exp 30/32: Fig 3, S3, S4)
  in_vivo/  embryo areas, EdU+ cardiomyocyte counts per heart (400 um LV free-wall boxes), embryo
            image tiles and outlines (Fig 4, S5)
  faers/    AERSMine FAERS count exports (trimmed to the study terms) and the MedDRA study-term table
scripts/    one script per figure; plot_style.py sets fonts and final panel sizes
outputs/    the panels (SVG) and statistics produced by the scripts, one folder per figure
```

## Installation

Tested with Python 3.10.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## Reproducing the figures

Run each script from the `scripts/` folder. Outputs are written to `outputs/<figure>/`. 

```bash
cd scripts
python ../model/modifyDrugODEs.py           # only needed if NetfluxODE*.py change (output already included)
python workflow_schematics.py               # Fig 1A, 2A, 3C, 4A, 5B
python fig1_SF1_virtual_drug_screen.py      # Fig 1C, S1A, S1B (+ node tables for Fig 1B, S2)
python figS1C_pairwise_drug_combinations.py # Fig S1C
python fig2_in_vitro_validation.py          # Fig 2C-E
python fig3_lithium_subnetwork.py           # Fig 3A, 3B, 3D (table for Cytoscape)
python fig3_model_predictions.py            # Fig 3E, 3G
python fig3_SF3_SF4_in_vitro.py             # Fig 3F, 3H, S3C-E, S4A-B
python fig4_in_vivo.py                      # Fig 4C, 4E
python figS5_embryo_area_overlays.py        # Fig S5
python fig5_SF6_pharmacovigilance.py        # Fig 5A, 5C, 5D, S6A, S6B
```

### Optional: regenerating the input tables

These two scripts rebuild inputs that are already included, and need resources that are not:

- `00_generate_drug_list.py` rebuilds the drug list from DrugBank (needs internet; see step 4 below).
- `00_prepare_meddra_terms.py` builds `data/faers/MedDRA_study_terms.csv` and trims the AERSMine
  exports. It needs a licensed MedDRA export (`data/meddra/MEDDRA.xlsx`) and the full AERSMine exports
  (`data/faers_raw/`), which are not redistributed.

## Running the drug screen on your own network

The screen works with any logic-based network model built in
[Netflux](https://github.com/saucermanlab/Netflux). The steps below follow the files used for this
paper; replace each with your own.

**1. Network model.** Use the Netflux Excel format, with `model/CMProliferationModel_KLW.xlsx` as a template:

- `species` sheet: `ID`, `Yinit`, `Ymax`, `tau`, and a `gene name` column with the human gene symbol(s)
  for each node, separated by `;` (e.g. `AKT1;AKT2;AKT3`). Gene names are only needed to find drugs in
  DrugBank (step 4).
- `reactions` sheet: `Rule` (e.g. `PDK1 & !p38 => AKT`), `Weight`, `n`, `EC50`.

**2. Export the ODEs.** Use Netflux's Python export and save the two files as `model/NetfluxODE.py` and
`model/NetfluxODE_params.py`. (`model/netflux.py` can also write Python code, but in a different layout
that step 3 does not read.)

**3. Add drug parameters.** `python model/modifyDrugODEs.py` writes `model/tempDrugODE.py` and
`model/tempDrugODE_params.py`. Every reaction gets three extra parameters (`dose`, `drugBinding`,
`drugAgonism`); by default no drug is applied. Re-run steps 2 and 3 whenever the network changes: drugs
are applied to reactions by their row order in the Excel file, so the Excel file and the export must
come from the same version of the network.

**4. Drug list.** `scripts/00_generate_drug_list.py` matches the `gene name` column against the DrugBank
target table (`data/drugbank/alldrugbank_v5_1_12.csv`, from DrugBank's target downloads). It then looks
up each drug's action (agonist/antagonist) and approval status on drugbank.ca and writes
`outputs/DrugsToSimulate_generated.csv`. Drugs with no clear action are dropped, and every drug is
marked `Competitive`. The lookup reads the web page layout, so check the result by hand. Then save the
curated list as `data/drugbank/DrugsToSimulate.csv`. You can also write this file yourself; the
simulation only reads these columns:

| Column | Meaning |
|---|---|
| `Drug` | drug name |
| `IsAgonist`, `IsAntagonist` | `Yes` / `No` |
| `AgonistTarget`, `AntagonistTarget` | target node ID(s) in the network (the `species` `ID`), separated by `;` |
| `DrugAction` | `Competitive`; any other value is treated as non-competitive |

The other columns (gene IDs, node indices, `DrugApproved`) are for reference only.

**5. Simulate.** `scripts/drug_simulation.py` provides `DrugModel`, which loads the network and the
drug list (paths at the top of the file) and finds the no-drug steady state. A drug changes every
reaction that produces its target node, with weight w between 0 (no drug) and 1 (saturating):

- competitive: the reaction's input activity is shifted by w, in the direction that increases
  (agonist) or decreases (antagonist) activation of the target
- non-competitive: the reaction's activation f becomes f(1 − w) + w (agonist) or f(1 − w) (antagonist)

Steady state is the end of a 50 time-unit simulation started from the no-drug steady state (`TSPAN` in
`drug_simulation.py`); check that this is long enough for your network.

```python
import sys; sys.path.insert(0, 'scripts')      # run from the repository folder
from drug_simulation import DrugModel

model = DrugModel()
i = model.drug_index('lithium')                # row in DrugsToSimulate.csv (case-insensitive match)
j = model.drug_index('palbociclib')
y = model.simulate(i, 1)                       # steady-state activity of every node, drug at w = 1
fold_change = y / model.y_base                 # vs no drug (nodes inactive at baseline give nan/inf)
both = model.simulate_combination([i, j], [1, 0.15])
dna = model.species_index('DNAreplication')
```

**6. Plots.** `fig1_SF1_virtual_drug_screen.py` runs the full screen. Set `OUTSPECS` (the output nodes
of your network) at the top of the file; the all-node tables (`drugResponseAllNodes*.txt`) are then
written before any plotting. The plot settings below it are specific to this paper: the drugs shown and
their order (`CLUSTER_ORDER`), nodes left out of the heatmap (`PSEUDO_INPUTS`) and the dose-response
drugs (`DOSE_RESPONSE_DRUGS`). Edit these for your network.
