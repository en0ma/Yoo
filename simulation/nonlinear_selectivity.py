"""Phenomenological Hill response; does not establish chemical energy or mechanism."""
import csv, math
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for bg,head,h,c,tau in product([.1,1,3,10,100,10000],[1,3,10,100],[1,2,4,8,12,20,40,80],[.3,1,3,10,30,100,300,1000,10000],[.001,.003,.01,.03]):
    def p(I):
        z=h*(math.log(c)-math.log(I))
        if z>=0:
            v=math.exp(-z)
            return v/(1+v)
        return 1/(1+math.exp(z))
    p0=p(bg)
    p10=p(bg+head)+(p0-p(bg+head))*math.exp(-.01/tau)
    p100=p0+(p10-p0)*math.exp(-.1/tau)
    rows.append([bg,head,h,c,tau,p0,p10,p100,p0<=.01 and p10>=.8 and p100<=.01])
with open("results/nonlinear_selectivity.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["background_lux","headlight_lux","hill","threshold_lux","tau_s","off","on_10ms","recovered_100ms","passes"]);w.writerows(rows)
print("NONLINEAR_SELECTIVITY",len(rows),sum(r[-1] for r in rows))
for bg in [.1,1,3,10,100,10000]:
    z=[r for r in rows if r[0]==bg]
    print("NONLINEAR_BACKGROUND",bg,len(z),sum(r[-1] for r in z))
