"""Conditional linear free-energy model, not fitted material data."""
import csv
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for g,s,photo in product([10,50,100,200,400,800],[-20,-10,-5,-1,0,1,5,10,20],[50,100,200,400,800,1600]):
    v=[g+s*(t-25) for t in [-20,85]]
    lo,hi=min(v),max(v)
    rows.append([g,s,photo,lo,hi,photo-hi,lo>=10 and photo-hi>=10])
with open("results/phase_stability.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["bias_J_m3","slope_J_m3_K","photo_drive_J_m3","min_dark_margin","max_dark_bias","min_active_margin","passes"]);w.writerows(rows)
print("PHASE_STABILITY",len(rows),sum(x[-1] for x in rows))
