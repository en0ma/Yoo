import csv
from pathlib import Path
for name in ["tensor_tolerance","tensor_redshift"]:
    p=Path("results")/(name+".csv")
    if not p.exists(): continue
    with p.open() as f: rows=list(csv.DictReader(f))
    transparent=[r for r in rows if float(r["min_relative_T"])>=.95]
    joint=[r for r in transparent if float(r["min_added_R"])>=.5]
    print("QUALIFICATION",name,len(rows),len(transparent),len(joint))
    for r in sorted(transparent,key=lambda r:float(r["min_added_R"]),reverse=True)[:5]:
        print("TOP_TRANSPARENT",name,r)
