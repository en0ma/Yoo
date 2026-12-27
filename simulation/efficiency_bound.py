"""Optimistic photon counting bound, not a switching or energy model."""
import csv
from pathlib import Path
from itertools import product
Path("results").mkdir(exist_ok=True)
rows=[]
for L,A,q,density,planes in product([1,3,10,100],[.0000673996,.001,.01,.02],[.02,.1,1],[.01,.1,1],[1,4,16]):
    N=L/300*.01/(6.62607015e-34*299792458/450e-9)
    p=N*A*q/(density*1e18*planes)
    rows.append([L,A,q,density,planes,p,.0001/p,p>=.0001])
with open("results/efficiency_bound.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["lux","absorption","quantum_yield","density_nm2","planes","conversion_upper_bound","gain_required","passes"]);w.writerows(rows)
print("EFFICIENCY_BOUND",len(rows),sum(x[-1] for x in rows))
