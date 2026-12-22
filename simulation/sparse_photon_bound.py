"""Optimistic photon bound using logged GS-065A peak absorption; not a chemical model."""
import csv
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
A=6.739963256430226e-5
with open("results/sparse_photon_bound.csv","w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["lux","ms","density_nm2","yield","planes","incident_photons_m2","absorbed_photons_m2","max_conversion_fraction","gain_for_0.0001_conversion"])
    for lux,ms,density,eta,planes in product([1,3,10,100],[1,10,100],[.01,.1,1],[.02,.1,1],[1,4,8,16]):
        photons=lux/300*ms/1000/(6.62607015e-34*299792458/450e-9)
        absorbed=photons*A
        fraction=min(1,absorbed*eta/(density*1e18*planes))
        w.writerow([lux,ms,density,eta,planes,photons,absorbed,fraction,.0001/fraction])
print("SPARSE_PHOTON_BOUND complete")
