"""Geometric lower bound for ideal one-dimensional angular channel coverage."""
import csv,math
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
with open("results/angular_coverage.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["distance_m","cone_half_angle_deg","source_center_deg","source_half_angle_deg","minimum_channels_60deg","fixed_forward_full_acceptance"])
    for d,a in product([10,20,50,100,200],[.25,.5,1,2,5]):
        center=math.degrees(math.atan2(3.5,d))
        rad=math.degrees(math.atan(.075/math.hypot(d,3.5)))
        count=math.ceil(60/(2*(a-rad))) if a>rad else None
        w.writerow([d,a,center,rad,count,center+rad<=a])
        print("ANGULAR_COVERAGE",d,a,center,rad,count,center+rad<=a)
