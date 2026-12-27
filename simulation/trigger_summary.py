import csv, collections, math
from pathlib import Path
groups=collections.defaultdict(list)
with open("results/subwavelength_trigger.csv") as f:
    for row in csv.DictReader(f):
        groups[tuple(float(row[k]) for k in ["index","period_um","height_um","fill"])].append(row)
rank=[]
for key,rows in groups.items():
    t=min(float(r["relative_specular_T"]) for r in rows)
    d=max(float(r["diffracted_T"]) for r in rows)
    a=max(float(r["absorption"]) for r in rows)
    gains=[float(r["absorption_gain"]) for r in rows if math.isfinite(float(r["absorption_gain"]))]
    g=max(gains,default=0)
    rank.append((*key,t,d,a,g,len(rows)==70 and t>=.95 and d<=.001 and a<=.02))
rank.sort(key=lambda r:(r[-1],r[-2]),reverse=True)
with open("results/trigger_summary.csv","w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["index","period_um","height_um","fill","min_relative_T","max_diffraction","max_absorption","peak_gain","passes"])
    w.writerows(rank)
print("TRIGGER_QUALIFICATION",len(rank),sum(r[-1] for r in rank))
for r in rank[:10]: print("TRIGGER_RANK",r)
