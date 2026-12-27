"""Equilibrium Hill model; does not establish kinetics or physical feasibility."""
import math,csv
from pathlib import Path
Path("results").mkdir(exist_ok=True)
with open("results/selectivity.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["background_lux","total_lux","contrast","minimum_hill_exponent","threshold_lux"])
    for bg in [.1,1,3,10,100,10000]:
        for ratio in [1.5,2,3,5,10,20,100]:
            h=math.log(396)/math.log(ratio)
            threshold=bg*99**(1/h)
            w.writerow([bg,bg*ratio,ratio,h,threshold])
