"""Ideal angular channels, diffuse background, point source fully accepted.
No physical optical or chemical implementation implied."""
import csv, math
from itertools import product
from pathlib import Path
Path("results").mkdir(exist_ok=True)
rows=[]
for bg,H,angle,leak,h,m in product([.1,1,10,100,10000],[1,10,100],[.25,.5,1,2,5],[0,.001,.01,.1],[8,20,40],[1.5,2,3]):
    B=bg*math.sin(math.radians(angle))**2
    def p(I,R): return 1/(1+(m*R/I)**h)
    off=p(B,B);on=p(B+H,B+leak*H)
    p10=on+(off-on)*math.exp(-10/3)
    recover=off+(on-off)*math.exp(-100/3)
    rows.append([bg,H,angle,leak,h,m,off,p10,on,recover,off<=.01 and p10>=.8 and on>=.8 and recover<=.01])
with open("results/sustained_directional.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["background_lux","headlight_lux","cone_half_angle_deg","reference_leakage","hill","threshold_multiplier","off","on_10ms","on_sustained","recovered","passes"]);w.writerows(rows)
print("SUSTAINED_DIRECTIONAL",len(rows),sum(r[-1] for r in rows))
for bg in [.1,1,10,100,10000]:
    z=[r for r in rows if r[0]==bg]
    print("SUSTAINED_BACKGROUND",bg,len(z),sum(r[-1] for r in z))
