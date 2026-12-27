"""Illustrative bulk spherical nucleation model, not a validated LC mechanism."""
import csv,math
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
kT=1.380649e-23*298
p=1.000456e-5
rows=[]
for J,rho,bias,gamma in product([1,5,10,20,50,100],[1e26,1e27,1e28],[1,10,100,1000],[1e-6,1e-5,1e-4,1e-3]):
    drive=p*rho*J*kT-bias
    radius=2*gamma/drive if drive>0 else math.inf
    barrier=16*math.pi*gamma**3/(3*drive**2)/kT if drive>0 else math.inf
    rows.append([J,rho,bias,gamma,drive,radius,barrier,drive>0 and barrier<=20 and radius<=100e-9])
with open("results/nucleation_bound.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["coupling_kT","density_m3","dark_bias_J_m3","interface_J_m2","drive_J_m3","radius_m","barrier_kT","passes"]);w.writerows(rows)
print("NUCLEATION_BOUND",len(rows),sum(x[-1] for x in rows))
