"""Uniform director, two equal anchoring surfaces; conditional dissipated-work proxy.
W is anchoring strength, not necessarily actual cycle dissipation."""
import csv
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for d,K,W,viscosity,n in product([64,92,120],[5,10,20],[1e-5,1e-4,2.511886e-4,1e-3],[.03,.1,.3],[1,16,216]):
    anch=W*d*1e-9/(K*1e-12)
    tau=viscosity*d*1e-9/(2*W)
    energy=n*W
    available=10/300*.01*.02*.1
    rows.append([d,K,W,viscosity,n,anch,tau,energy,available/energy,anch>=1 and tau<=.01 and energy<=available])
with open("results/anchoring_cycle.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["gap_nm","elastic_pN","anchoring_J_m2","viscosity_Pa_s","layers","anchoring_ratio","relaxation_s","work_proxy_J_m2","available_ratio","passes"]);w.writerows(rows)
print("ANCHORING_CYCLE",len(rows),sum(x[-1] for x in rows))
