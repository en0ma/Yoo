"""Independent parameter bounds, not jointly measured compound properties.
Yield range: https://doi.org/10.1002/adma.202522702 Table 1.
Extinction and half-life grid exploratory; peak optical gain proxy optimistic."""
import csv,math
from pathlib import Path
from itertools import product
Path("results").mkdir(exist_ok=True)
rows=[]
for L,e,q,half in product([1,3,10,100],[1e4,5e4,1e5,2e5],[.0013,.02,.1,.19],[.001,.006,.01,.015]):
    k=L/300/(6.62607015e-34*299792458/450e-9)*1000*math.log(10)*e/6.02214076e23*1e-4*q*1.138738
    b=math.log(2)/half
    p=k/(k+b)*(-math.expm1(-(k+b)*.01))
    reset=math.exp(-b*.1)
    rows.append([L,e,q,half,p,.0001/p,reset,p>=.0001 and reset<=.01])
with open("results/literature_kinetics.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["lux","extinction","yield","half_life_s","conversion","gain_required","relative_residual","passes"]);w.writerows(rows)
print("LITERATURE_KINETICS",len(rows),sum(x[-1] for x in rows))
