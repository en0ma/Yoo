"""Summarize existing thermal CSV; missing temperatures fail coverage."""
import csv
from collections import defaultdict
from pathlib import Path
groups=defaultdict(list)
with open("results/thermal.csv") as f:
    for r in csv.DictReader(f):
        groups[tuple(r[k] for k in ["reference_dn","clearing_C","beta","pairs"])].append(r)
with open("results/thermal_summary.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["reference_dn","clearing_C","beta","pairs","complete_temperature_coverage","min_relative_T","min_added_R","passes"])
    for key,rows in groups.items():
        complete={float(r["temperature_C"]) for r in rows}=={-20,20,40,60,85}
        t=min(float(r["relative_T"]) for r in rows);g=min(float(r["min_added_R"]) for r in rows)
        row=[*key,complete,t,g,complete and t>=.95 and g>=.5]
        w.writerow(row);print("THERMAL_SUMMARY",row,flush=True)
