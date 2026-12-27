"""2D square dielectric resonators; isotropic LC endpoint proxy, lossless.
Specular transmission and total reflection, not chemical activation."""
import numpy as np, grcwa,csv
from itertools import product
from pathlib import Path
w=np.linspace(.38,.78,21)
v=np.exp(-.5*((w-.555)/.05)**2)
spectra=[v*(np.exp(-.5*((w-.45)/.015)**2)+np.exp(-.5*((w-.56)/.065)**2)),v*w**-5/np.expm1(14387.77/(3200*w)),v*sum(np.exp(-.5*((w-c)/.012)**2) for c in [.44,.49,.55,.59,.62])]
def raw_solve(n,p,h,f,host,wl,a,phi,pol,nG=49,kind='single',loss=.0001):
    o=grcwa.obj(nG,[p,0],[0,p],1/wl,np.deg2rad(a),np.deg2rad(phi),verbose=0)
    o.Add_LayerUniform(0,1);o.Add_LayerGrid(h,64,64);o.Add_LayerUniform(0,1.52**2)
    o.Init_Setup(Gmethod=0)
    x=(np.arange(64)+.5)/64-.5
    mask=(abs(x[:,None])<f/2)&(abs(x[None,:])<f/2)
    X,Y=x[:,None],x[None,:]
    if kind=='pair':
        mask=(abs(abs(X)-.25)<f/4)&(abs(Y)<f/2)
    elif kind=='slot':
        mask=(abs(X)<f/2)&(abs(Y)<f/2)&(abs(X)>.06)
    o.GridLayer_geteps(np.where(mask,n*n,(host+1j*loss)**2).ravel())
    o.MakeExcitationPlanewave(int(pol==0),0,int(pol==1),0,order=0)
    R,T=o.RT_Solve(normalize=1,byorder=1)
    z=np.where(np.all(o.G==0,axis=1))[0][0]
    assert -1e-7 <= 1-sum(R)-sum(T) <= 1
    kxy=np.array([np.sin(np.deg2rad(a))*np.cos(np.deg2rad(phi)),np.sin(np.deg2rad(a))*np.sin(np.deg2rad(phi))])+o.G*wl/p
    propagating=np.sum(kxy*kxy,axis=1)<1.52**2
    evanescent=float(np.sum(np.abs(T[~propagating])))
    if evanescent>1e-5: raise ValueError(f'Nonphysical evanescent flux {evanescent}')
    return np.array([sum(R),T[z],sum(T[propagating])-T[z],1-sum(R)-sum(T)])

Path("results").mkdir(exist_ok=True)
with open("results/resonator_host_absorption.csv","w",newline="") as out:
    wr=csv.writer(out)
    wr.writerow(["kind","n","period_um","height_um","width_fraction","wavelength_um","angle","azimuth","pol","relative_T","absorption","reference_absorption","volume_normalized_gain","nG"])
    for kind,n,p,h,f in product(['single','pair','slot'],[2.,2.4],[.12,.15],[.24,.48],[.5,.75]):
        x=(np.arange(64)+.5)/64-.5
        X,Y=x[:,None],x[None,:]
        mask=(abs(X)<f/2)&(abs(Y)<f/2)
        if kind=='pair': mask=(abs(abs(X)-.25)<f/4)&(abs(Y)<f/2)
        if kind=='slot': mask=mask&(abs(X)>.06)
        frac=1-mask.mean()
        rows=[]
        for wl,a,phi,pol in product([.45,.55,.65],[0,30,60,75],[0,45],[0,1]):
            ref=raw_solve(1.52,p,h,0,1.52,wl,a,phi,pol,49,'single',.0001)
            val=raw_solve(n,p,h,f,1.52,wl,a,phi,pol,49,kind,.0001)
            assert ref[3]>0 and abs(val[2])<1e-5
            row=[kind,n,p,h,f,wl,a,phi,pol,val[1]/ref[1],val[3],ref[3],val[3]/(ref[3]*frac),49]
            wr.writerow(row);rows.append(row)
        out.flush()
        print("HOST_ABSORPTION",kind,n,p,h,f,min(x[9] for x in rows),max(x[10] for x in rows),min(x[12] for x in rows),max(x[12] for x in rows),flush=True)
