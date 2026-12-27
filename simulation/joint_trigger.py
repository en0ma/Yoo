import csv, math
from itertools import product
from pathlib import Path
L=216*650e-9/4*(1/1.5094+1/1.7657)
Path("results").mkdir(exist_ok=True)
with open("results/joint_trigger.csv","w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["lux","D","density_nm2","eta","planes","threshold_fraction","photon_ms","relaxation_ms","sequential_ms","passes"])
    count=passed=0
    for lux,D,density,eta,n,p in product([1,3,10,100],[1e-12,1e-11,1e-10,1e-9,1e-8],[.01,.1,1],[.02,.1,1],range(1,65),[.0001,.001,.01]):
        flux=lux/300/(6.62607015e-34*299792458/450e-9)
        photon_ms=1000*p*n*density*1e18/(flux*eta)
        relax_ms=1000*(L/n)**2/(math.pi**2*D)
        total=photon_ms+relax_ms
        ok=total<=10
        w.writerow([lux,D,density,eta,n,p,photon_ms,relax_ms,total,ok])
        count+=1;passed+=ok
    print("JOINT_TRIGGER",count,passed)
