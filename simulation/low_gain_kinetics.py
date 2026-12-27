"""Optimistic optically thin kinetic model; gain proxies not molecular measurements."""
import csv, math
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for L,e,q,F,tau in product([1,3,10,100],[1e4,5e4,1e5,2e5],[.02,.5,1],[1,1.03929593896,1.1387380152],[.001,.003,.01,.02]):
    k=L/300/(6.62607015e-34*299792458/450e-9)*(1000*math.log(10)*e/6.02214076e23*1e-4)*q*F
    p=k/(k+1/tau)*(-math.expm1(-(k+1/tau)*.01))
    reset=math.exp(-.1/tau)
    rows.append([L,e,q,F,tau,p,.0001/p,reset,p>=.0001 and reset<=.01])
with open("results/low_gain_kinetics.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["lux","extinction","yield","gain_proxy","tau_s","conversion","required_amplification","relative_residual","passes"]);w.writerows(rows)
print("LOW_GAIN_KINETICS",len(rows),sum(x[-1] for x in rows))
