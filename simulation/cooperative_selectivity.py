"""Optimistic cooperative switching bound, not a demonstrated chemical mechanism."""
import csv, math
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
A=6.739963256430226e-5
E=6.62607015e-34*299792458/450e-9
rows=[]
for bg,head,eta,density,G,tau in product([.1,1,3,10,100,10000],[1,3,10,100],[.02,.1,1],[.01,.1,1],[1,100,1000,10000,100000,1000000],[.001,.01,.1]):
    def rate(lux): return G*lux/300/E*A*eta/(density*1e18)
    b=1/tau
    a=rate(bg)
    p0=a/(a+b)
    a=rate(bg+head)
    pe=a/(a+b)
    p10=pe+(p0-pe)*math.exp(-(a+b)*.01)
    a=rate(bg)
    p100=p0+(p10-p0)*math.exp(-(a+b)*.1)
    rows.append([bg,head,eta,density,G,tau,p0,p10,p100,p0<=.01 and p10>=.8 and p100<=.01])
with open("results/cooperative_selectivity.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["background_lux","headlight_lux","yield","density_nm2","gain","reset_s","background_fraction","on_fraction_10ms","recovered_fraction_100ms","passes"]);w.writerows(rows)
print("COOPERATIVE_SELECTIVITY",len(rows),sum(r[-1] for r in rows))
for bg in [.1,1,3,10,100,10000]:
    z=[r for r in rows if r[0]==bg]
    print("COOPERATIVE_BACKGROUND",bg,len(z),sum(r[-1] for r in z))
