"""Optimistic monochromatic photon bound with coupled absorption and density."""
import csv, math
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for lux,e,q,density,planes,F in product([1,3,10,100],[10000,50000,100000,200000],[.02,.5,1],[.01,.1,1],[1,4,16],[1,10,100]):
    sigma=1000*math.log(10)*e/6.02214076e23*1e-4
    N=density*1e18*planes
    A=-math.expm1(-sigma*N*F)
    photons=lux/300*.01/(6.62607015e-34*299792458/450e-9)
    p=photons*A*q/N
    rows.append([lux,e,q,density,planes,F,A,p,A<=.02 and p>=.0001])
with open("results/coupled_absorption.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["lux","extinction_L_mol_cm","quantum_yield","density_nm2","planes","field_path_factor","absorption","conversion_bound","passes"]);w.writerows(rows)
print("COUPLED_ABSORPTION",len(rows),sum(x[-1] for x in rows))
