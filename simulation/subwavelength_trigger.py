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
with open("results/subwavelength_trigger.csv","w",newline="") as f:
    wr=csv.writer(f)
    wr.writerow(["index","period_um","height_um","fill","wavelength_um","angle_deg","polarization","harmonics_requested","R","T","T_specular","absorption","diffracted_T","relative_specular_T","absorption_gain"])
    for n,p,h,fill,w,a,pol in product([2.,2.4],[.12,.15,.18],[.12,.18,.24],[.25,.5],[.38,.45,.55,.65,.78],[0,5,15,30,45,60,75],[0,1]):
        r,t,ts,A=solve(n,p,h,fill,w,a,pol,.0001,25)
        ci=np.cos(np.deg2rad(a));ct=np.sqrt(1-(np.sin(np.deg2rad(a))/1.52)**2)
        rr=((1.52*ci-ct)/(1.52*ci+ct))**2 if pol==0 else ((ci-1.52*ct)/(ci+1.52*ct))**2
        _,_,_,ref=solve(1.52,p,h,fill,w,a,pol,.0001,25)
        wr.writerow([n,p,h,fill,w,a,pol,25,r,t,ts,A,t-ts,ts/(1-rr),A/ref if ref>1e-10 else float("nan")])
print("SUBWAVELENGTH_TRIGGER complete")
