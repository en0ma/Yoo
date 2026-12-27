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
Path("results").mkdir(exist_ok=True)
waves=[.38,.45,.55,.65,.78]
angles=[0,5,15,30,45,60,75]
rank=[]
with open("results/sparse_trigger.csv","w",newline="") as f:
    wr=csv.writer(f)
    wr.writerow(["index","period_um","height_um","fill","min_relative_T","max_diffraction","max_absorption","peak_gain","min_gain","mean_gain","passes"])
    for n,p,h,fill in product([1.6,2.,2.4],[.08,.12,.15],[.02,.06,.10],[.02,.05,.10,.20]):
        ts=[];ds=[];ab=[];gs=[]
        for w,a,pol in product(waves,angles,[0,1]):
            r,t,s,A=solve(n,p,h,fill,w,a,pol,.0001,25)
            ci=np.cos(np.deg2rad(a));ct=np.sqrt(1-(np.sin(np.deg2rad(a))/1.52)**2)
            rr=((1.52*ci-ct)/(1.52*ci+ct))**2 if pol==0 else ((ci-1.52*ct)/(ci+1.52*ct))**2
            _,_,_,ref=solve(1.52,p,h,fill,w,a,pol,.0001,25)
            ts.append(s/(1-rr));ds.append(t-s);ab.append(A);gs.append(A/ref if ref>1e-10 else 0)
        row=[n,p,h,fill,min(ts),max(ds),max(ab),max(gs),min(gs),float(np.mean(gs)),min(ts)>=.95 and max(ds)<=.001 and max(ab)<=.02]
        wr.writerow(row);f.flush();rank.append(row)
rank.sort(key=lambda r:(r[-1],r[-2]),reverse=True)
print("SPARSE_QUALIFICATION",len(rank),sum(r[-1] for r in rank))
for r in rank[:12]:print("SPARSE_RANK",r)
