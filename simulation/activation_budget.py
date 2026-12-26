"""Optimistic independent molecular switching bound; not a material prediction."""
import csv, math
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
sigma=1000*math.log(10)*100000/6.02214076e23
with open("results/activation_budget.csv","w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["lux","response_ms","target_delta_n","assumed_full_delta_n","photon_flux_cm2_s","conversion_fraction","required_rate_gain"])
    for lux,ms,dn in product([.1,1,3,10,100,1000],[1,10,100],[.05,.1,.15,.2]):
        flux=lux/300/1e4/(6.62607015e-34*299792458/450e-9)
        k=sigma*flux
        t=ms/1000
        fraction=-math.expm1(-k*t)
        gain=-math.log1p(-dn/.25)/(k*t)
        w.writerow([lux,ms,dn,.25,flux,fraction,gain])
        if lux==10 and ms==10:print("ACTIVATION",dn,fraction,gain)
