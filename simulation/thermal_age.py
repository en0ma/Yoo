import math,csv,itertools
from pathlib import Path
rows=[]
for T,k,a,E,F in itertools.product([-20,0,25,45,65,85],[1e-11,1e-10,1e-9],[1e-9,1e-8,1e-7],[.3,.6,.9],[.1,.3,.6]):
    x=(1/298.15-1/(T+273.15))/8.617333262e-5
    kt=k*math.exp(E*x); at=a*math.exp(F*x)
    C=math.exp(-kt*5*365.25*86400-at*1e6)
    rows.append([T,k,a,E,F,kt,at,C,C>=.9])
Path("results").mkdir(exist_ok=True)
with open("results/thermal_age.csv","w") as f:
    w=csv.writer(f);w.writerow(["temperature_C","reference_age_rate_s","reference_fatigue_per_cycle","age_activation_eV","fatigue_activation_eV","age_rate_s","fatigue_per_cycle","retention","pass"]);w.writerows(rows)
print("THERMAL_AGE",len(rows),sum(r[-1] for r in rows))
