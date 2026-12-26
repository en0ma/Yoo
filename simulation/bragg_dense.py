"""Ideal lossless switchable multilayers; imposed index states, not chemical activation."""
import csv
from itertools import product
import numpy as np
import grcwa
from pathlib import Path
waves=np.linspace(.4,.7,31)
v=np.exp(-.5*((waves-.555)/.05)**2)
led=v*(np.exp(-.5*((waves-.45)/.015)**2)+np.exp(-.5*((waves-.56)/.065)**2))
def solve(w,a,pol,centers,pairs,host):
    o=grcwa.obj(9,[.15,0],[0,.15],1/w,np.deg2rad(a),0,verbose=0)
    o.Add_LayerUniform(0,1)
    for c in centers:
        for _ in range(pairs):
            o.Add_LayerUniform(c/(4*1.72),host**2)
            o.Add_LayerUniform(c/(4*1.52),1.52**2)
    o.Add_LayerUniform(0,1.52**2)
    o.Init_Setup()
    o.MakeExcitationPlanewave(int(pol==0),0,int(pol==1),0,order=0)
    R,T=o.RT_Solve(normalize=1)
    assert np.isfinite(R+T) and abs(R+T-1)<.005
    return R,T
Path("results").mkdir(exist_ok=True)
with open("results/bragg_dense.csv","w",newline="") as f:
    wr=csv.writer(f)
    wr.writerow(["centers_um","pairs_per_band","thickness_um","min_relative_T","min_active_R","min_added_R","passes"])
    for centers,pairs in product([tuple(np.linspace(.42,.82,5)),tuple(np.linspace(.42,.82,9)),tuple(np.linspace(.45,.75,7)),tuple(np.linspace(.48,.85,7))],[8,16,24]):
        ts=[];rs=[];ds=[]
        for a,pol in product([0,30,60],[0,1]):
            off=np.array([solve(w,a,pol,centers,pairs,1.52) for w in waves])
            on=np.array([solve(w,a,pol,centers,pairs,1.72) for w in waves])
            ci=np.cos(np.deg2rad(a)); ct=np.sqrt(1-(np.sin(np.deg2rad(a))/1.52)**2)
            rr=((1.52*ci-ct)/(1.52*ci+ct))**2 if pol==0 else ((ci-1.52*ct)/(ci+1.52*ct))**2
            ts.append(np.average(off[:,1],weights=v)/(1-rr))
            rs.append(np.average(on[:,0],weights=led))
            ds.append(np.average(on[:,0]-off[:,0],weights=led))
        row=[str(tuple(map(float,centers))),pairs,sum(centers)*pairs*(1/1.72+1/1.52)/4,min(ts),min(rs),min(ds),min(ts)>=.95 and min(ds)>=.5]
        wr.writerow(row);f.flush();print(row,flush=True)
