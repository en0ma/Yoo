"""Normal incidence aligned uniaxial layers; constant measured principal indices."""
import numpy as np
import csv
from pathlib import Path
from itertools import product
w=np.linspace(.38,.78,201)
v=np.exp(-.5*((w-.555)/.05)**2)
led=v*(np.exp(-.5*((w-.45)/.015)**2)+np.exp(-.5*((w-.56)/.065)**2))
def reflect(no,ne,pairs,mode,pol,active,fixed,ne_ref):
    m=np.broadcast_to(np.eye(2,dtype=complex),(len(w),2,2)).copy()
    for c in np.linspace(.45,.75,7):
        for j in range(pairs):
            axis=0 if mode=="parallel" else j%2
            n=ne if active and axis==pol else no
            for index,d in [(n,c/(4*ne_ref)),(fixed,c/(4*fixed))]:
                p=2*np.pi*index*d/w
                co=np.cos(p);si=1j*np.sin(p)
                m=m@np.stack([co,si/index,si*index,co],axis=-1).reshape(-1,2,2)
    y=(m[:,1,0]+fixed*m[:,1,1])/(m[:,0,0]+fixed*m[:,0,1])
    return abs((1-y)/(1+y))**2

# Hypothetical material families, not fitted measurements.
Path("results").mkdir(exist_ok=True)
with open("results/thermal.csv","w",newline="") as f:
    wr=csv.writer(f);wr.writerow(["reference_dn","clearing_C","beta","temperature_C","pairs","no","ne","relative_T","min_added_R"])
    for dn,tc,beta,t,pairs in product([.25,.30,.35],[60,100,125],[.20,.25],[-20,20,40,60,85],[16,24,32]):
        if t>=tc:continue
        fixed=1.52
        delta=dn*((tc-t)/(tc-20))**beta
        mean=fixed+dn/3-.0004*(t-20)
        no=mean-delta/3;ne=mean+2*delta/3
        ts=[];gs=[]
        for pol in [0,1]:
            off=reflect(no,ne,pairs,"crossed",pol,False,fixed,fixed+dn)
            on=reflect(no,ne,pairs,"crossed",pol,True,fixed,fixed+dn)
            ts.append(np.average(1-off,weights=v)/(1-((1-fixed)/(1+fixed))**2))
            gs.append(np.average(on-off,weights=led))
        row=[dn,tc,beta,t,pairs,no,ne,min(ts),min(gs)]
        wr.writerow(row)
        if t==85 and beta==.25:print("THERMAL",row,flush=True)
