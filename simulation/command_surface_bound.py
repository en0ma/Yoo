"""Optimistic surface command bound: independent converted sites influence circular domains.
No measured domain radius or propagation speed is assumed."""
import math,csv
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for lux,ext,q,g,rho,radius in product([1,3,10,100],[50000,200000],[.02,.19],[1,10,100],[.01,.1,1],[10,30,100,300,1000]):
    sigma=1000*math.log(10)*ext/6.02214076e23*1e-4
    rate=lux/300/(6.62607015e-34*299792458/450e-9)*sigma*q*g
    b=math.log(2)/.015
    p=rate/(rate+b)*(-math.expm1(-(rate+b)*.01))
    coverage=-math.expm1(-rho*p*math.pi*radius**2)
    rows.append([lux,ext,q,g,rho,radius,p,coverage,coverage>=.8])
with open("results/command_surface_bound.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["lux","extinction","quantum_yield","gain","sites_nm2","domain_radius_nm","converted_fraction","coverage_proxy","passes"]);w.writerows(rows)
print("COMMAND_SURFACE",len(rows),sum(x[-1] for x in rows))
