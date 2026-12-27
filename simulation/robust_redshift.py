"""Exact decoupled TE/TM transfer matrices for diagonal uniaxial tensors.
Incidence in x-z plane; director along x,y,z only. No arbitrary azimuth.
Constant indices, lossless, imposed orientation states. Fixed layers hypothetically match the full inactive LC tensor.
"""
import numpy as np
import csv
from itertools import product
from pathlib import Path
w=np.linspace(.38,.78,201)
v=np.exp(-.5*((w-.555)/.05)**2)
spectra=[v*(np.exp(-.5*((w-.45)/.015)**2)+np.exp(-.5*((w-.56)/.065)**2)),v*w**-5/np.expm1(14387.77/(3200*w)),v*sum(np.exp(-.5*((w-c)/.012)**2) for c in [.44,.49,.55,.59,.62])]
def mode(e,a,pol):
    ex,ey,ez=e;s=np.sin(np.deg2rad(a))
    if pol==0:
        kz=np.sqrt(ey-s*s);return kz,kz
    kz=np.sqrt(ex*(1-s*s/ez));return kz,ex/kz
def reflect(no,ne,pairs,a,pol,active,swap,err_o,err_e,centers,thickness_error):
    m=np.broadcast_to(np.eye(2,dtype=complex),(len(w),2,2)).copy()
    iso=np.full(3,no**2)
    for c in centers:
        for j in range(pairs):
            e=iso.copy();e[(j+swap)%2 if active else 2]=ne**2
            fixed=np.array([(no+err_o)**2,(no+err_o)**2,(ne+err_e)**2])
            for tensor,d in [(e,c/(4*ne)),(fixed,c/(4*no))]:
                kz,q=mode(tensor,a,pol);p=2*np.pi*kz*d*(1+thickness_error)/w
                co=np.cos(p);si=1j*np.sin(p)
                m=m@np.stack([co,si/q,si*q,co],axis=-1).reshape(-1,2,2)
    _,qs=mode(iso,a,pol);_,qa=mode(np.ones(3),a,pol)
    y=(m[:,1,0]+qs*m[:,1,1])/(m[:,0,0]+qs*m[:,0,1])
    return abs((qa-y)/(qa+y))**2


Path("results").mkdir(exist_ok=True)
with open("results/robust_redshift.csv","w",newline="") as f:
    wr=csv.writer(f);wr.writerow(["bands","pairs","ordinary_error","extraordinary_error","thickness_error","min_relative_T","min_added_R","passes"])
    no,ne=1.5094,1.7657
    for n,pairs,eo,ee,dt in product([7,9],[24,32],[-.01,0,.01],[-.02,0,.02],[-.02,0,.02]):
        centers=np.linspace(.45,.85,n);ts=[];gs=[]
        for a,pol,swap in product([0,15,30,45,60,75],[0,1],[0,1]):
            off=reflect(no,ne,pairs,a,pol,False,swap,eo,ee,centers,dt)
            on=reflect(no,ne,pairs,a,pol,True,swap,eo,ee,centers,dt)
            _,qs=mode(np.full(3,no**2),a,pol);_,qa=mode(np.ones(3),a,pol)
            base=((qa-qs)/(qa+qs))**2
            ts.append(np.average(1-off,weights=v)/(1-base))
            gs.extend(np.average(on-off,weights=s) for s in spectra)
        t=min(ts);g=min(gs);row=[n,pairs,eo,ee,dt,t,g,t>=.95 and g>=.5]
        wr.writerow(row);print("ROBUST_REDSHIFT",row,flush=True)
