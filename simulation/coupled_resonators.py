"""2D square dielectric resonators; isotropic LC endpoint proxy, lossless.
Specular transmission and total reflection, not chemical activation."""
import numpy as np, grcwa,csv
from itertools import product
from pathlib import Path
w=np.linspace(.38,.78,21)
v=np.exp(-.5*((w-.555)/.05)**2)
spectra=[v*(np.exp(-.5*((w-.45)/.015)**2)+np.exp(-.5*((w-.56)/.065)**2)),v*w**-5/np.expm1(14387.77/(3200*w)),v*sum(np.exp(-.5*((w-c)/.012)**2) for c in [.44,.49,.55,.59,.62])]
def raw_solve(n,p,h,f,host,wl,a,phi,pol,nG=49,kind='single'):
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
    o.GridLayer_geteps(np.where(mask,n*n,host*host).ravel())
    o.MakeExcitationPlanewave(int(pol==0),0,int(pol==1),0,order=0)
    R,T=o.RT_Solve(normalize=1,byorder=1)
    z=np.where(np.all(o.G==0,axis=1))[0][0]
    assert abs(sum(R)+sum(T)-1)<.005
    kxy=np.array([np.sin(np.deg2rad(a))*np.cos(np.deg2rad(phi)),np.sin(np.deg2rad(a))*np.sin(np.deg2rad(phi))])+o.G*wl/p
    propagating=np.sum(kxy*kxy,axis=1)<1.52**2
    evanescent=float(np.sum(np.abs(T[~propagating])))
    if evanescent>1e-5: raise ValueError(f'Nonphysical evanescent flux {evanescent}')
    return sum(R),T[z],sum(T[propagating])-T[z]

def solve(n,p,h,f,host,wl,a,phi,pol,nG=49,kind='single'):
    try:
        return raw_solve(n,p,h,f,host,wl,a,phi,pol,nG,kind)
    except np.linalg.LinAlgError:
        print('SINGULAR_RETRY',n,p,h,f,host,wl,a,phi,pol,flush=True)
        left=np.array(raw_solve(n,p,h,f,host,wl*(1-1e-6),a,phi,pol,nG,kind))
        right=np.array(raw_solve(n,p,h,f,host,wl*(1+1e-6),a,phi,pol,nG,kind))
        if np.max(abs(left-right))>0.005: raise ValueError('Unresolved cutoff sensitivity')
        return (left+right)/2
# Uniform index-matched benchmark against analytic Fresnel coefficients.
for a,phi,pol in product([0,30,60,75],[0,45],[0,1]):
    ci=np.cos(np.deg2rad(a));ct=np.sqrt(1-(np.sin(np.deg2rad(a))/1.52)**2)
    rr=((1.52*ci-ct)/(1.52*ci+ct))**2 if pol==0 else ((ci-1.52*ct)/(ci+1.52*ct))**2
    R,T,D=solve(1.52,.18,.12,.35,1.52,.55,a,phi,pol)
    print("FRESNEL_CHECK",a,phi,pol,R,T,D,rr,flush=True)
    assert max(abs(R-rr),abs(T-(1-rr)),abs(D))<1e-5
Path("results").mkdir(exist_ok=True)
with open("results/coupled_resonators.csv","w",newline="") as out:
    wr=csv.writer(out);wr.writerow(["kind","n","period_um","height_um","width_fraction","min_relative_spec_T","min_added_R","max_off_diffraction","passes"])
    for kind,n,p,h,f in product(['single','pair','slot'],[2.,2.4],[.12,.15],[.24,.48],[.5,.75]):
        ts=[];gs=[];ds=[]
        for a,phi,pol in product([0,30,60,75],[0,45],[0,1]):
            off=np.array([solve(n,p,h,f,1.52,x,a,phi,pol,kind=kind) for x in w])
            on=np.array([solve(n,p,h,f,1.77,x,a,phi,pol,kind=kind) for x in w])
            ci=np.cos(np.deg2rad(a));ct=np.sqrt(1-(np.sin(np.deg2rad(a))/1.52)**2)
            rr=((1.52*ci-ct)/(1.52*ci+ct))**2 if pol==0 else ((ci-1.52*ct)/(ci+1.52*ct))**2
            ts.append(np.average(off[:,1],weights=v)/(1-rr))
            gs.extend(np.average(on[:,0]-off[:,0],weights=s) for s in spectra)
            ds.append(max(off[:,2]))
            assert max(abs(off[:,2]))<1e-5 and max(abs(on[:,2]))<1e-5
        t,g,d=min(ts),min(gs),max(ds)
        row=[kind,n,p,h,f,t,g,d,t>=.95 and g>=.5 and d<=.001]
        wr.writerow(row);out.flush();print("RESONANT",row,flush=True)
