"""Hypothetical molecular parameter sweep, not fitted to individual compounds."""
import csv, math
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for e,q,t,lux in product([1000,10000,100000],[.1,.5,1],[.001,.01,.1,1],[1,10,100]):
    k=1000*math.log(10)*e/6.02214076e23*lux/300/1e4/(6.62607015e-34*299792458/450e-9)*q
    p=k/(k+1/t)*(-math.expm1(-(k+1/t)*.01))
    residual=math.exp(-.1/t)
    rows.append([e,q,t,lux,p,residual,p>=.0001 and residual<=.01])
with open("results/molecular_kinetics.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["extinction_L_mol_cm","quantum_yield","lifetime_s","lux","fraction_10ms","relative_residual_100ms","passes"]);w.writerows(rows)
print("MOLECULAR_KINETICS",len(rows),sum(r[-1] for r in rows))
