"""Illustrative two-state kinetic model, not evidence of cooperative chemistry.
dp/dt = G*k*(1-p) - p/tau. G is hypothetical rate amplification.
"""
import math,csv
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
sigma=1000*math.log(10)*1e5/6.02214076e23
with open("results/cooperative_bound.csv","w",newline="") as f:
    wr=csv.writer(f)
    wr.writerow(["lux","gain","recovery_tau_ms","fraction_10ms","fraction_steady","fraction_after_100ms_dark","passes"])
    for lux,g,tau in product([.1,1,3,10,100,1000],[1,100,1000,10000,100000,1000000],[1,10,100,1000]):
        k=sigma*lux/300/1e4/(6.62607015e-34*299792458/450e-9)
        a=g*k;b=1000/tau
        steady=a/(a+b)
        p=steady*(-math.expm1(-(a+b)*.01))
        dark=p*math.exp(-b*.1)
        wr.writerow([lux,g,tau,p,steady,dark,p>=.8 and dark<=.01])
