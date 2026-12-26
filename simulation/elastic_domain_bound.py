"""Optimistic diffusion-like domain coverage with continuous photoconversion and recovery.
Not a director-field or phase-transition simulation."""
import math,csv
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for lux,g,rho,K,visc in product([1,3,10,100],[1,10,100],[.01,.1,1],[5,10,20],[.03,.1,.3]):
    sigma=1000*math.log(10)*200000/6.02214076e23*1e-4
    k=lux/300/(6.62607015e-34*299792458/450e-9)*sigma*.19*g
    b=math.log(2)/.015
    D=K*1e-12/visc
    t=.01
    # Integral of surviving converted-site density times age-dependent disk area.
    # Birth rate k*(1-p(s)); p(s) is exact two-state population.
    dt=t/1000
    exponent=0
    for i in range(1000):
        s=(i+.5)*dt
        p=k/(k+b)*(-math.expm1(-(k+b)*s))
        age=t-s
        exponent+=rho*1e18*k*(1-p)*math.exp(-b*age)*math.pi*4*D*age*dt
    C=-math.expm1(-exponent)
    rows.append([lux,g,rho,K,visc,D,math.sqrt(4*D*t)*1e9,C,C>=.8])
with open("results/elastic_domain_bound.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["lux","gain","density_nm2","K_pN","viscosity_Pas","D_m2_s","max_characteristic_radius_nm","coverage_proxy","passes"]);w.writerows(rows)
print("ELASTIC_DOMAIN",len(rows),sum(x[-1] for x in rows))
