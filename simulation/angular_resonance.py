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
# Coarse guided-mode resonance screen, followed by fine angular scan.
Path("results").mkdir(exist_ok=True)
rows=[]
for n,p,h,fill in product([2.,2.4],[.24,.30,.36,.42],[.08,.16,.24],[.1,.25,.5]):
    data=[]
    for w,a,pol in product([.45,.55,.65],[0,10,20,30,45,60,75],[0,1]):
        r,t,ts,A=solve(n,p,h,fill,w,a,pol,.0001,25)
        ci=np.cos(np.deg2rad(a));ct=np.sqrt(1-(np.sin(np.deg2rad(a))/1.52)**2)
        rr=((1.52*ci-ct)/(1.52*ci+ct))**2 if pol==0 else ((ci-1.52*ct)/(ci+1.52*ct))**2
        data.append((w,a,pol,ts/(1-rr),t-ts,A))
    peak=max(data,key=lambda x:x[-1])
    rows.append([n,p,h,fill,min(x[3] for x in data),max(x[4] for x in data),*peak])
rows.sort(key=lambda x:x[-1],reverse=True)
with open("results/angular_resonance.csv","w",newline="") as f:
    wr=csv.writer(f);wr.writerow(["n","period","height","fill","min_relative_T","max_diffraction","peak_w","peak_angle","peak_pol","peak_relative_T","peak_diffraction","peak_A"]);wr.writerows(rows)
qualified=[x for x in rows if x[4]>=.95 and x[5]<=.001 and x[-1]<=.02]
print("ANGULAR_RESONANCE",len(rows),len(qualified),flush=True)
for x in qualified[:5]:print("ANGULAR_QUALIFIED",x,flush=True)
with open("results/angular_fine.csv","w",newline="") as f:
    wr=csv.writer(f);wr.writerow(["n","period","height","fill","w","angle","pol","nG","R","T","T_specular","A"])
    selected=rows[:3]+qualified[:3]
    for n,p,h,fill,_,_,w,a,pol,*_ in selected:
        for angle in np.linspace(max(0,a-5),min(75,a+5),41):
            for ng in [25,49]:
                wr.writerow([n,p,h,fill,w,angle,pol,ng,*solve(n,p,h,fill,w,angle,pol,.0001,ng)])
print("ANGULAR_FINE_COMPLETE",flush=True)
