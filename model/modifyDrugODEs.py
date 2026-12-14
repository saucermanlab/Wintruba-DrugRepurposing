
# Written by  Lavie Ngo, adapted from Matlab code by Ani Chandrabhatla 
# Created: 06/29/2024
# Updated 07/04/2024 by Kaitlyn Wintruba: Changed inserted code to work with modified Netflux python export ODE

# Modifies ODE files generated from Netflux to allow for drug simulations

from pathlib import Path

MODEL_DIR = Path(__file__).resolve().parent

# INPUTS: Netflux-exported ODE and parameter files (in this folder)
NetfluxODE = MODEL_DIR / 'NetfluxODE.py'
NetfluxODE_params = MODEL_DIR / 'NetfluxODE_params.py'

# OUTPUTS (written to this folder): tempDrugODE.py and tempDrugODE_params.py

#%%
def modifyDrugODEs(NetfluxODE, NetfluxODE_params):

# Modifying Netflux ODE file
    # New lines to be inserted into the drug ODE file
    drugODEs = [
        '# start of drug simulation ODE functions\n',
        'def calculate_fact(EC50, n, w, x):\n',
        '\tbeta = (EC50**n - 1) / (2*EC50**n - 1)\n',
        '\tK = (beta - 1)**(1 / n)\n',
        '\tcalc_fact = w * (beta * x**n) / (K**n + x**n)\n',
        '\n',
        '\tif calc_fact > w:\n',
        '\t\tcalc_fact = w  # cap fact(x) <= 1\n',
        '\telif calc_fact > 1:\n',
        '\t\tcalc_fact = 1\n',
        '\telif calc_fact < 0:\n',
        '\t\tcalc_fact = 0\n',
        '\treturn calc_fact\n',
        '\n',
        'def act(x, rpar):\n',
        '\t# Extract parameters from rpar\n',
        '\tw = rpar[0]\n',
        '\tn = rpar[1]\n',
        '\tEC50 = rpar[2]\n',
        '\tdose = rpar[3]\n',
        '\tdrugBinding = rpar[4]\n',
        '\tdrugAgonism = rpar[5]\n',
        '\n',
        '\t# Adjust x based on drugBinding\n',
        '\tif drugBinding == 1:\n',
        '\t\tx = x - dose\n',
        '\t# Ensure x is within [0,1]\n',
        '\tx = max(0, x)\n',
        '\tx = min(1, x)\n',
        '\n',
        '\t# Calculate fact using calculateFact function\n',
        '\tfact = calculate_fact(EC50, n, w, x)\n',
        '\n',
        '# Handle drug effects\n',
        '\tif drugBinding == -1 and drugAgonism == 1:\n',
        '\t\tfact = fact * (1 - dose) + dose\n',
        '\telif drugBinding == -1 and drugAgonism == -1:\n',
        '\t\tfact = fact * (1 - dose)\n',
        '\treturn fact\n',
        '\n',
        'def inhib(x, rpar):\n',
        '\t# Extract parameters from rpar\n',
        '\tw = rpar[0]\n',
        '\tn = rpar[1]\n',
        '\tEC50 = rpar[2]\n',
        '\tdose = rpar[3]\n',
        '\tdrugBinding = rpar[4]\n',
        '\tdrugAgonism = rpar[5]\n',
        '\n',
        '\t# Adjust x based on drugBinding\n',
        '\tif drugBinding == 1:\n',
        '\t\tx = x + dose\n',
        '\t# Ensure x is within [0,1]\n',
        '\tx = max(0, x)\n',
        '\tx = min(1, x)\n',
        '\n',
        '\t# Calculate fact using calculateFact function\n',
        '\tfact = calculate_fact(EC50, n, w, x)\n',
        '\tfinhib = w - fact\n',
        '\n',
        '\tif drugBinding == -1 and drugAgonism == 1:\n',
        '\t\tfinhib = finhib * (1 - dose) + dose\n',
        '\telif drugBinding == -1 and drugAgonism == -1:\n',
        '\t\tfinhib = finhib * (1 - dose)\n',
        '\treturn finhib\n',
        '\n',
        'def OR(x, y):\n',
        '\t# OR logic gate\n',
        '\treturn x + y - x * y\n',
        '\n',
        'def AND(w, reactList):\n',
        '\t# AND logic gate, multiplying all of the reactants together\n',
        '\tif w == 0:\n',
        '\t\tz = 0\n',
        '\telse:\n',
        '\t\tp = np.array(reactList).prod()\n',
        '\t\tz = p/w**(len(reactList)-2)\n',
        '\treturn z\n',
        '# end drug simulation ODE functions\n'
    ]

    # Read the Netflux ODE file
    with open(NetfluxODE, 'r') as f:
        ofile = f.readlines()

    # Find the line containing '# utility functions' and remove all lines after
    p1 = '# utility functions'
    utility_functions_index = next((i for i, line in enumerate(ofile) if p1 in line), None)
    new_ofile = ofile[:utility_functions_index+1]

    # insert drugODEs after line containing '# utility functions'
    new_ofile.extend(drugODEs)
        
    # Find line in ODE file where 'def' is located and replace it with new 'def' line
    p4 = 'def'
    res4 = next((i for i, line in enumerate(new_ofile) if p4 in line), None)
    new_ofile[res4] = '\ndef ODEfunc(t,y,params):\n'

    # Find line where 'rpar' is located and replace with new 'rpar' line
    p5 = "rpar"
    res5 = next((i for i, line in enumerate(new_ofile) if p5 in line), None)
    new_ofile[res5] = '\trpar, tau, ymax, speciesNames = params\n'
    
    # New lines to be inserted into the ODE file to unpack the parameters
    ODE_params = [ 
        '\n\tw = rpar[0]\n',
        '\tn = rpar[1]\n',
        '\tEC50 = rpar[2]\n',
        '\tdose = rpar[3]\n',
        '\tdrug_binding = rpar[4]\n',
        '\tdrug_agonism = rpar[5]\n',
        '\trpar = np.array([w, n, EC50, dose, drug_binding, drug_agonism])\n\n',
    ]
    
    # Insert ODE parameters after line containing 'rpar'
    new_ofile[res5+1:res5+1] = ODE_params

    # Write the modified ODE file to 'tempDrugODE.py'
    with open(MODEL_DIR / 'tempDrugODE.py', 'w') as f:
        f.writelines(new_ofile)


# Modifying Netflux params file
    # New lines to be inserted into the Params file
    drugParams = [
        '\n\t# New parameters for drug simulations \n',
        '\tdose = np.ones(len(w))\n',
        '\tdrugBinding = np.zeros(len(w))\n',
        '\tdrugAgonism = np.zeros(len(w))\n\n',
        '\trpar = np.array([w, n, EC50, dose, drugBinding, drugAgonism])\n',
        '\tparams = np.array([rpar,tau,ymax,speciesNames], dtype = object)\n\n',
    ]

    # Read Nexflux params file
    with open(NetfluxODE_params, 'r') as f:
        pfile = f.readlines()

    # Find line that contains 'EC50' in params file and insert new drug parameters after
    p3 = 'EC50'
    res3 = next((i for i, line in enumerate(pfile) if p3 in line), None)
    if res3 is not None:
        pfile[res3+1:res3] = drugParams

    # Find line in params file where 'def' is located and replace it with new 'def' line
    p4 = 'def'
    res4 = next((i for i, line in enumerate(pfile) if p4 in line), None)
    pfile[res4] = 'def loadParams():\n'
    
    # Find line in params file where 'return' is located and replace it with new 'return' line
    p6 = 'return'
    res6 = next((i for i, line in enumerate(pfile) if p6 in line), None)
    pfile[res6] = '\treturn params, y0'

    # Write modified params file to 'tempDrugODE_params.py'
    with open(MODEL_DIR / 'tempDrugODE_params.py', 'w') as f:
            f.writelines(pfile)

    # Return status
    status = 'tempDrugODE.py and tempDrugODE_params.py created!'
    return status

if __name__ == '__main__':
    status = modifyDrugODEs(NetfluxODE, NetfluxODE_params)
    print(status)
