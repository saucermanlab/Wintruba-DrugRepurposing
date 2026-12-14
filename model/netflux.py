from datetime import date
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from attrs import define
from numpy.typing import ArrayLike, NDArray
from scipy.integrate import solve_ivp

NOT = '!'
AND = '&'
GENERATES = '=>'
NULL = ''

SPECIES_ID = 'speciesID'
Y0 = 'y0'
YMAX = 'ymax'
TAU = 'tau'
RXN_ID = 'reactionID'
SIGN = 'sign'
RULE = 'rule'
WEIGHT = 'w'
HILL = 'n'
HALFMAX = 'EC50'
ALL_PARAMS = ', '.join((TAU, YMAX, Y0, WEIGHT, HILL, HALFMAX))
ODE_PARAMS = ', '.join((TAU, YMAX, WEIGHT, HILL, HALFMAX))

EXCEL_PARAMS = {
	SPECIES_ID: 'ID',
	Y0: 'Yinit',
	YMAX: 'Ymax',
	TAU: 'tau',
	RXN_ID: 'ID',
	RULE: 'Rule',
	WEIGHT: 'Weight',
	HILL: 'n',
	HALFMAX: 'EC50'
}

SPECIES_COLS = SPECIES_ID, Y0, YMAX, TAU
RXN_COLS = RXN_ID, RULE, WEIGHT, HILL, HALFMAX

# utility functions
def act(x: float, w: float, n: float, EC50: float) -> float: 
	# hill activation function with parameters w (weight), n (Hill coeff), EC50 
	beta = ((EC50**n) - 1)/(2*EC50**n - 1) 
	# K = (beta-1)**(1/n) 
	fact = w*(beta*x**n)/(beta - 1 + x**n) 
	if fact > w: 
		fact = w 
	return fact
 
def inhib(x: float, w: float, n: float, EC50: float): 
	# inverse hill function with parameters w (weight), n (Hill coeff), EC50 
	finhib = w - act(x, w, n, EC50) 
	return finhib
 
def or_func(*inputs: float): 
	# OR logic gate
	sum = 0.0
	for input in inputs:
		sum = sum + input - sum*input 
	return sum
 
def and_func(w: float, reactList: ArrayLike) -> float: 
	# AND logic gate, multiplying all of the reactants together 
	if w == 0.0: 
		z = 0.0
	else: 
		p = np.array(reactList).prod() 
		z = p/w**(len(reactList)-2) 
	return z

@define
class NetfluxModel:
	name: str
	t: float
	species: pd.DataFrame
	_species_default: dict[str, dict[str, float]]
	reactions: pd.DataFrame
	_reactions_default: dict[str, dict[str, float]]
	graph: nx.DiGraph

	@classmethod
	def from_xlsx(cls, path) -> 'NetfluxModel':
		if not isinstance(path, Path):
			path = Path(path)
		species_df = (
			pd.read_excel(
				path,
				sheet_name = 'species',
				header = 1,
				usecols = [EXCEL_PARAMS[col] for col in SPECIES_COLS],
				dtype = {EXCEL_PARAMS[col]: np.dtype(str) if col == SPECIES_ID else np.dtype(float) for col in SPECIES_COLS}
			)
			.rename(columns={EXCEL_PARAMS[col]: col for col in SPECIES_COLS})
			.set_index(SPECIES_ID)
		)
		rxns_df = (
			pd.read_excel(
				path,
				sheet_name = 'reactions',
				header = 1,
				usecols = [EXCEL_PARAMS[col] for col in RXN_COLS],
				dtype = {EXCEL_PARAMS[col]: np.dtype(str) if col in {RXN_ID, RULE} else np.dtype(float) for col in RXN_COLS}
			)
			.rename(columns={EXCEL_PARAMS[col]: col for col in RXN_COLS})
			.set_index(RXN_ID)
		)
		
		# Build graph representation of network
		edges = cls._build_edge_list(list(species_df.index), rxns_df[RULE])
		g = nx.DiGraph()
		g.add_edges_from(edges)

		return cls(path.stem, 0.0, species_df, species_df.to_dict(), rxns_df, rxns_df.to_dict(), g)
	
	@staticmethod
	def _build_edge_list(species: list[str], reactions: pd.Series) -> list[tuple]:
		nodes = [NULL] + species
		edges = []

		for reaction_id, reaction in reactions.items():
			lhs, rhs = [side.strip() for side in reaction.split(GENERATES)]
			inputs = [input.strip() for input in lhs.split(AND)]
			bad_inputs = {input for input in inputs if input.lstrip(NOT) not in nodes}
			if bad_inputs:
				raise ValueError(f'{bad_inputs} not found in species list')
			output = rhs.strip()
			if output not in nodes:
				raise ValueError(f'{output} not found in species list')
			
			if len(inputs) == 1:
				end_node = output
			else:
				end_node = lhs
				if lhs not in nodes:
					nodes.append(lhs)
				edges.append((lhs, output, {SIGN: 1, RXN_ID: reaction_id}))
			for input in inputs:
				sign = -1 if input.startswith(NOT) else 1
				edges.append((input.lstrip(NOT), end_node, {SIGN: sign, RXN_ID: reaction_id}))
		
		return edges
	
	def ODEFunc(self, t: float, y: NDArray[np.float64]) -> NDArray[np.float64]:
		def generate_term(predecessor: str, sign: int, rxn_id: str):
			if predecessor in self.species.index:
				args = y[self.species.index.get_loc(predecessor)], self.reactions.loc[rxn_id, WEIGHT], self.reactions.loc[rxn_id, HILL], self.reactions.loc[rxn_id, HALFMAX]
				if sign == 1:
					return act(*args)
				else:
					return inhib(*args)
			elif predecessor == NULL:
				return self.reactions.loc[rxn_id, WEIGHT]
			else:
				predpreds = list(self.graph.predecessors(predecessor))
				return and_func(self.reactions.loc[rxn_id, WEIGHT], [generate_term(predpred, self.graph.edges[predpred, predecessor][SIGN], rxn_id) for predpred in predpreds])
		
		def species_flux(species_index: int, species: str):
			preds: list[str] = list(self.graph.predecessors(species))
			signs: list[int] = [self.graph.edges[pred, species][SIGN] for pred in preds]
			rxn_ids: list[str] = [self.graph.edges[pred, species][RXN_ID] for pred in preds]
			pred_terms = [generate_term(pred, sign, rxn_id) for pred, sign, rxn_id in zip(preds, signs, rxn_ids)]
			if len(pred_terms) == 1:
				return (pred_terms[0]*self.species.loc[species, YMAX] - y[species_index])/self.species.loc[species, TAU]
			else:
				return (or_func(*pred_terms)*self.species.loc[species, YMAX] - y[species_index])/self.species.loc[species, TAU]

		dydt = np.array([species_flux(i, species) for i, species in enumerate(self.species.index)])
		return dydt

	def integrate(self, delta_t: float, t_eval: NDArray[np.float64]|None = None) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
		if delta_t < 0:
			raise ValueError('Cannot integrate backwards in time')
		tspan = [self.t, self.t + delta_t]
		sol = solve_ivp(self.ODEFunc, tspan, self.species[Y0].array, t_eval=t_eval)
		t, y = sol.t, sol.y
		self.t = t[-1]
		self.species[Y0] = y[:, -1]
		return t, y

	def reset_state(self):
		self.t = 0.0
		self.species[Y0] = pd.Series(self._species_default[Y0])

	def reset_parameters(self):
		self.species[YMAX] = pd.Series(self._species_default[YMAX])
		self.species[TAU] = pd.Series(self._species_default[TAU])
		self.reactions = pd.DataFrame.from_dict(self._reactions_default).rename_axis(index=RXN_ID)

	def _generate_ode_source(self) -> str:
		code_header = f"""# autogenerated on {date.today().strftime('%Y-%m-%d')}

import numpy as np
"""
		code_body_params = 'def loadParams():\n'
		code_body_ode = f'def ODEfunc(t, y, {ODE_PARAMS}):\n'
		code_footer = """
# utility functions
 
def act(x, w, n, EC50): 
	# hill activation function with parameters w (weight), n (Hill coeff), EC50 
	beta = ((EC50**n)-1)/(2*EC50**n-1) 
	K = (beta-1)**(1/n) 
	fact = w*(beta*x**n)/(K**n+x**n) 
	if fact > w: 
		fact = w 
	return fact
 
def inhib(x, w, n, EC50): 
	# inverse hill function with parameters w (weight), n (Hill coeff), EC50 
	finhib = w - act(x, w, n, EC50) 
	return finhib
 
def OR(*inputs): 
	# OR logic gate
	sum = 0
	for input in inputs:
		sum = sum + input - sum*input 
	return sum
 
def AND(w, reactList): 
	# AND logic gate, multiplying all of the reactants together 
	if w == 0: 
		z = 0 
	else: 
		p = np.array(reactList).prod() 
		z = p/w**(len(reactList)-2) 
	return z
"""
		
		# Generate parameter definitions
		code_body_params += '\t# species parameters\n'
		code_body_params += f'\tspeciesNames = {list(self.species.index)}\n'
		for var in (Y0, YMAX, TAU):
			code_body_params += f'\t{var} = np.array({self.species[var].to_list()})\n'
		code_body_params += '\t# reaction parameters\n'
		for var in (WEIGHT, HILL, HALFMAX):
			code_body_params += f'\t{var} = np.array({self.reactions[var].to_list()})\n'
		code_body_params += f'\treturn speciesNames, {ALL_PARAMS}\n\n'

		# Generate ODE function
		# This parallels the structure of NetfluxModel.ODEFunc
		for i, s in enumerate(self.species.index):
			code_body_ode += f'\t{s} = {i}\n'
		for i, r in enumerate(self.reactions.index):
			code_body_ode += f'\t{r} = {i}\n'
		code_body_ode += f'\tdydt = np.zeros({len(self.species.index)})\n'
		
		def generate_term(predecessor: str, sign: int, rxn_index: int):
			if predecessor in self.species.index:
				return ('act' if sign == 1 else 'inhib') + '(' + ','.join([f'y[{predecessor}]', *(f'{var}[{rxn_index}]' for var in (WEIGHT, HILL, HALFMAX))]) + ')'
			elif predecessor == NULL:
				return f'w[{rxn_index}]'
			else:
				predpreds = list(self.graph.predecessors(predecessor))
				return f'AND(w[{rxn_index}], [{", ".join([generate_term(predpred, self.graph.edges[predpred, predecessor][SIGN], rxn_index) for predpred in predpreds])}])'

		for s in self.species.index:
			species_ode = f'dydt[{s}] = '
			preds = list(self.graph.predecessors(s))
			signs = [self.graph.edges[pred, s][SIGN] for pred in preds]
			rxn_indices = [self.graph.edges[pred, s][RXN_ID] for pred in preds]
			pred_terms = [generate_term(pred, sign, rxn_index) for pred, sign, rxn_index in zip(preds, signs, rxn_indices)]
			if len(pred_terms) == 1:
				species_ode += f'({pred_terms[0]}*ymax[{s}] - y[{s}])/tau[{s}]'
			else:
				species_ode += f'(OR({", ".join(pred_terms)})*ymax[{s}] - y[{s}])/tau[{s}]'
			code_body_ode += f'\t{species_ode}\n'
		
		code_body_ode += "\treturn dydt\n"
		return code_header + code_body_params + code_body_ode + code_footer

	def _generate_run_source(self, module_name: str) -> str:
		return f"""# autogenerated on {date.today().strftime('%Y-%m-%d')}

import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
import {module_name}

[speciesNames, {ALL_PARAMS}] = {module_name}.loadParams()

# Run simulation
tspan = [0, 10]
sol = solve_ivp({module_name}.ODEfunc, tspan, {Y0}, args=({ODE_PARAMS}))
t, y = sol.t, sol.y

# Plot simulation results
plt.plot(t, y.T)
plt.xlabel('Time')
plt.ylabel('Fractional activity')
plt.legend(speciesNames)
"""

	def export_py_code(self, module_name: str|None = None):
		if module_name == None:
			module_name = self.name
		print(f'Writing to {module_name}.py...')
		with open(f'{module_name}.py', 'w') as f:
			f.write(self._generate_ode_source())
		print(f'Writing to {module_name}_run.py...')
		with open(f'{module_name}_run.py', 'w') as f:
			f.write(self._generate_run_source(module_name))
