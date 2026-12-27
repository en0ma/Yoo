"""Exploratory gas-phase screening; excitation energies are not switching rates."""
import csv, subprocess
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft, tdscf
import numpy as np
out=Path("results");out.mkdir(exist_ok=True)
candidates={"azobenzene":"c1ccc(/N=N/c2ccccc2)cc1","aminoazobenzene":"Nc1ccc(/N=N/c2ccccc2)cc1","push_pull":"CN(C)c1ccc(/N=N/c2ccc([N+](=O)[O-])cc2)cc1","ortho_fluoro_amino":"Nc1ccc(/N=N/c2c(F)cccc2F)cc1"}
with (out/"molecular_screen.csv").open("w",newline="") as f:
    w=csv.writer(f);w.writerow(["candidate","smiles","root","energy_eV","wavelength_nm","oscillator_strength"])
    for name,smi in candidates.items():
        mol=Chem.AddHs(Chem.MolFromSmiles(smi))
        assert AllChem.EmbedMolecule(mol,randomSeed=42)==0
        AllChem.MMFFOptimizeMolecule(mol)
        work=out/name;work.mkdir(exist_ok=True)
        xyz=work/"input.xyz";Chem.MolToXYZFile(mol,str(xyz))
        subprocess.run(["xtb","input.xyz","--opt","--gfn","2"],cwd=work,check=True,stdout=(work/"xtb.log").open("w"))
        atoms="\n".join((work/"xtbopt.xyz").read_text().splitlines()[2:])
        m=gto.M(atom=atoms,basis="def2-svp",unit="Angstrom",verbose=0)
        mf=dft.RKS(m);mf.xc="cam-b3lyp";mf.kernel()
        assert mf.converged,name
        td=tdscf.TDA(mf);td.nstates=8;td.kernel()
        assert np.all(td.converged),name
        for i,(energy,osc) in enumerate(zip(td.e*27.211386,td.oscillator_strength())):
            w.writerow([name,smi,i+1,energy,1239.841984/energy,osc])
        f.flush()
        print("MOLECULAR_SCREEN",name,flush=True)
