"""Conditional direct-work budget, not a bound on downhill or stored-energy switching."""
import csv
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for lux,A,eta,d,g in product([1,3,10,100],[6.73996325643e-5,.001,.01,.02],[.01,.1,1],[1e-7,1e-6,43.133e-6],[10,100,400,1600]):
    available=lux/300*.01*A*eta
    required=d*g
    rows.append([lux,A,eta,d,g,available,required,available/required,available>=required])
with open("results/energy_budget.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["lux","absorption","work_efficiency","depth_m","assumed_work_J_m3","available_J_m2","required_J_m2","ratio","passes"]);w.writerows(rows)
print("ENERGY_BUDGET",len(rows),sum(x[-1] for x in rows))
