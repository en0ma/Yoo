"""RCWA weakly absorbing grating proxy. Absorption is not molecular conversion."""
import csv
from pathlib import Path
from itertools import product
import numpy as np
import grcwa
def solve(n,p,h,fill,w,a,pol,k,nG):
    o=grcwa.obj(nG,[p,0],[0,p/8],1/w,np.deg2rad(a),0,verbose=0)
    o.Add_LayerUniform(0,1)
    o.Add_LayerGrid(h,128,64)
    o.Add_LayerUniform(0,1.52**2)
    o.Init_Setup(Gmethod=0)
    x=(np.arange(128)+.5)/128
    eps=np.where(x<fill,n*n,(1.52+1j*k)**2)
    o.GridLayer_geteps(np.repeat(eps[:,None],64,axis=1).ravel())
    o.MakeExcitationPlanewave(int(pol==0),0,int(pol==1),0,order=0)
    R,T=o.RT_Solve(normalize=1,byorder=1)
    zero=np.flatnonzero(np.all(o.G==0,axis=1))[0]
    r,t,ts=float(np.sum(R)),float(np.sum(T)),float(T[zero])
    A=1-r-t
    assert A>=-1e-5 and t-ts>=-1e-5,(r,t,ts,A)
    return r,t,ts,A
# Screen weak modulation and thin gratings; compare absorption to matched host.
Path("results").mkdir(exist_ok=True)
rows=[]
for n,p,h,fill in product([1.55,1.65,1.8,2.0],[.18,.24,.30,.36],[.02,.04,.08],[.05,.15,.3]):
    data=[]
    for w,a,pol in product([.38,.45,.55,.65,.78],[0,15,30,45,60,75],[0,1]):
        r,t,ts,A=solve(n,p,h,fill,w,a,pol,.0001,25)
        _,_,_,ref=solve(1.52,p,h,fill,w,a,pol,.0001,25)
        ci=np.cos(np.deg2rad(a));ct=np.sqrt(1-(np.sin(np.deg2rad(a))/1.52)**2)
        rr=((1.52*ci-ct)/(1.52*ci+ct))**2 if pol==0 else ((ci-1.52*ct)/(ci+1.52*ct))**2
        data.append((ts/(1-rr),t-ts,A,A/max(ref,1e-12)))
    T=min(x[0] for x in data);D=max(x[1] for x in data);A=max(x[2] for x in data)
    rows.append([n,p,h,fill,T,D,A,max(x[3] for x in data),min(x[3] for x in data),T>=.95 and D<=.001 and A<=.02])
rows.sort(key=lambda x:(x[-1],x[-3]),reverse=True)
with open("results/weak_resonance.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["n","period","height","fill","min_relative_T","max_diffraction","max_A","peak_gain","min_gain","passes"]);w.writerows(rows)
print("WEAK_RESONANCE",len(rows),sum(x[-1] for x in rows),flush=True)
for x in rows[:10]:print("WEAK_RANK",x,flush=True)
