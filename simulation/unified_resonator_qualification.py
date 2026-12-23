"""Join identical resonator geometries; conditional optical/kinetic screen, not road qualification."""
import csv, math
from pathlib import Path
from collections import defaultdict
P=Path("results")
def key(x):
    return (x["kind"],)+tuple(float(x[k]) for k in ["n","period_um","height_um","width_fraction"])
with open(P/"coupled_resonators.csv") as f:
    optical={key(x):x for x in csv.DictReader(f)}
host=defaultdict(list)
with open(P/"resonator_host_absorption.csv") as f:
    for x in csv.DictReader(f): host[key(x)].append(x)
assert len(optical)==48 and set(optical)==set(host)
sigma=1000*math.log(10)*200000/6.02214076e23*1e-4
flux=10/300/(6.62607015e-34*299792458/450e-9)
b=math.log(2)/.015
with open(P/"unified_resonator_qualification.csv","w",newline="") as f:
    wr=csv.writer(f);wr.writerow(["kind","n","period_um","height_um","width_fraction","min_T","min_added_R","max_diffraction","max_absorption","min_gain","max_gain","conversion_proxy","optical_pass","kinetics_proxy_pass","joint_proxy_pass"])
    count=0
    for k,o in optical.items():
        h=host[k];assert len(h)==48
        t=min(float(o["min_relative_spec_T"]),min(float(x["relative_T"]) for x in h))
        g=float(o["min_added_R"]);d=float(o["max_off_diffraction"])
        A=max(float(x["absorption"]) for x in h)
        lo=min(float(x["volume_normalized_gain"]) for x in h)
        hi=max(float(x["volume_normalized_gain"]) for x in h)
        rate=flux*sigma*.19*lo
        p=rate/(rate+b)*(-math.expm1(-(rate+b)*.01))
        op=t>=.95 and g>=.5 and d<=.001 and A<=.02
        kp=p>=.0001 and math.exp(-b*.1)<=.01
        row=[*k,t,g,d,A,lo,hi,p,op,kp,op and kp]
        wr.writerow(row);count+=op and kp
        print("QUALIFICATION",row,flush=True)
    print("JOINT_PROXY_PASS",count)
