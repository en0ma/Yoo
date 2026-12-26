"""Exploratory isotropic, lossless periodic grating screening, not road validation."""
import csv
from pathlib import Path
from itertools import product
import numpy as np
import grcwa

waves=np.linspace(.4,.7,16)
weights=np.exp(-.5*((waves-.555)/.05)**2)
led=weights*(np.exp(-.5*((waves-.45)/.015)**2)+np.exp(-.5*((waves-.56)/.065)**2))
angles=[0,30,60]
def solve(n,p,h,f,host,w,angle,pol,nG=15):
    o=grcwa.obj(nG,[p,0],[0,p/8],1/w,np.deg2rad(angle),0,verbose=0)
    o.Add_LayerUniform(0,1)
    o.Add_LayerGrid(h,128,64)
    o.Add_LayerUniform(0,1.52**2)
    o.Init_Setup(Gmethod=0)
    x=(np.arange(128)+.5)/128
    o.GridLayer_geteps(np.repeat(np.where(x<f,n*n,host*host)[:,None],64,axis=1).ravel())
    o.MakeExcitationPlanewave(int(pol==0),0,int(pol==1),0,order=0)
    R,T=o.RT_Solve(normalize=1)
    assert abs(R+T-1)<.005,(R,T)
    return float(R),float(T)
Path("results").mkdir(exist_ok=True)
with open("results/screen.csv","w",newline="") as f:
    writer=csv.writer(f)
    writer.writerow(["material","index","period_um","depth_um","fill","min_relative_T","min_active_R_LED","min_added_R_LED","passes"])
    for name,p,h,fill in product(["SiN","TiO2","matched_polymer"],[.18,.24,.30,.36],[.08,.16,.24],[.25,.5,.75]):
        n={"SiN":2.0,"TiO2":2.4,"matched_polymer":1.52}[name]
        normal=[]; active=[]; added=[]
        for a,pol in product(angles,[0,1]):
            off=np.array([solve(n,p,h,fill,1.52,w,a,pol) for w in waves])
            on=np.array([solve(n,p,h,fill,1.72,w,a,pol) for w in waves])
            # Bare air/glass Fresnel transmission for the same polarization.
            ci=np.cos(np.deg2rad(a)); ct=np.sqrt(1-(np.sin(np.deg2rad(a))/1.52)**2)
            rr=((1.52*ci-ct)/(1.52*ci+ct))**2 if pol==0 else ((ci-1.52*ct)/(ci+1.52*ct))**2
            normal.append(np.average(off[:,1],weights=weights)/(1-rr))
            active.append(np.average(on[:,0],weights=led))
            added.append(np.average(on[:,0]-off[:,0],weights=led))
        t,r,d=min(normal),min(active),min(added)
        writer.writerow([name,n,p,h,fill,t,r,d,t>=.95 and d>=.5])
        f.flush()
        print(name,p,h,fill,t,r,d,flush=True)
print("Screening complete")
