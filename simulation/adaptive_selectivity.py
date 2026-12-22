"""Adaptive Hill model with background tracking; hypothetical, not a chemical mechanism."""
import csv, math
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for bg,head,h,m,tau,adapt in product([.1,1,3,10,100,10000],[1,3,10,100],[4,8,12,20,40,80],[1.1,1.5,2,3,5],[.001,.003,.01],[.01,.1,1]):
    def eq(I,B):
        z=h*math.log(m*B/I)
        if z>=0:
            v=math.exp(-z);return v/(1+v)
        return 1/(1+math.exp(z))
    B=bg;p=eq(bg,B);p0=p
    dt=.0001
    for i in range(1100):
        I=bg+head if i<100 else bg
        B=I+(B-I)*math.exp(-dt/adapt)
        target=eq(I,B)
        p=target+(p-target)*math.exp(-dt/tau)
        if i==99:p10=p
    rows.append([bg,head,h,m,tau,adapt,p0,p10,p,p0<=.01 and p10>=.8 and p<=.01])
with open("results/adaptive_selectivity.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["background_lux","headlight_lux","hill","threshold_multiplier","tau_s","adapt_s","off","on_10ms","recovered_100ms","passes"]);w.writerows(rows)
print("ADAPTIVE_SELECTIVITY",len(rows),sum(r[-1] for r in rows))
for bg in [.1,1,3,10,100,10000]:
    z=[r for r in rows if r[0]==bg]
    print("ADAPTIVE_BACKGROUND",bg,len(z),sum(r[-1] for r in z))
