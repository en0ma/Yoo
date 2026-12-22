"""Poisson independent-site nucleation bounds; not device reliability certification."""
import csv,math
from pathlib import Path
from itertools import product
Path("results").mkdir(exist_ok=True)
with open("results/stochastic_activation.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["sites","attempt_Hz","temperature_C","min_dark_barrier_kT","max_on_barrier_kT","required_reduction_kT","required_reduction_eV"])
    for N,nu,C in product([1,1e3,1e6,1e9,1e12],[1e3,1e6,1e9,1e12],[-20,25,85]):
        dark=math.log(N*nu*28800/-math.log1p(-1e-6))
        on=math.log(N*nu*.01/-math.log(.01))
        w.writerow([N,nu,C,dark,on,dark-on,(dark-on)*8.617333262e-5*(C+273.15)])
print("STOCHASTIC_ACTIVATION",60)
