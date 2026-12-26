"""Optimistic photon conservation bound, not a switching kinetics model."""
import csv
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
with open("results/surface_photon_budget.csv","w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["lux","ms","interfaces","density_per_nm2","utilization","conversion_upper_bound"])
    for lux,ms,n,density,eta in product([.1,1,10,100],[1,10,100],[1,2,48,432],[.01,.1,1],[.001,.01,.02,1]):
        photons=lux/300*ms/1000/(6.62607015e-34*299792458/450e-9)
        p=min(1,photons*eta/(n*density*1e18))
        w.writerow([lux,ms,n,density,eta,p])
