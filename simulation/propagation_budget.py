"""Ideal diffusion relaxation and directed front bounds; no validated chemistry."""
import csv, math
from itertools import product
from pathlib import Path
L=216*650e-9/4*(1/1.5094+1/1.7657)
Path("results").mkdir(exist_ok=True)
with open("results/propagation_budget.csv","w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["trigger_planes","max_distance_m","diffusivity_m2_s","characteristic_ms","front_speed_required_m_s"])
    for n,D in product([1,2,4,8,16,32],[1e-12,1e-11,1e-10,1e-9,1e-8]):
        # One-sided propagation within each equal segment.
        d=L/n
        w.writerow([n,d,D,1000*d*d/(math.pi**2*D),d/.01])
