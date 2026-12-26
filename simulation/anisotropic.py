"""Normal incidence aligned uniaxial layers; constant measured principal indices."""
import numpy as np
import csv
from pathlib import Path
from itertools import product
w=np.linspace(.38,.78,201)
v=np.exp(-.5*((w-.555)/.05)**2)
led=v*(np.exp(-.5*((w-.45)/.015)**2)+np.exp(-.5*((w-.56)/.065)**2))
def reflect(no,ne,pairs,mode,pol,active):
    m=np.broadcast_to(np.eye(2,dtype=complex),(len(w),2,2)).copy()
    for c in np.linspace(.45,.75,7):
        for j in range(pairs):
            axis=0 if mode=="parallel" else j%2
            n=ne if active and axis==pol else no
            for index,d in [(n,c/(4*ne)),(no,c/(4*no))]:
                p=2*np.pi*index*d/w
                co=np.cos(p);si=1j*np.sin(p)
                m=m@np.stack([co,si/index,si*index,co],axis=-1).reshape(-1,2,2)
    y=(m[:,1,0]+no*m[:,1,1])/(m[:,0,0]+no*m[:,0,1])
    return abs((1-y)/(1+y))**2
Path("results").mkdir(exist_ok=True)
with open("results/anisotropic.csv","w",newline="") as f:
    wr=csv.writer(f);wr.writerow(["material","pairs","orientation","thickness_um","min_relative_T","min_added_R","mean_added_R"])
    for (name,no,ne),pairs,mode in product([("E7",1.5217,1.7472),("MLC2132",1.5094,1.7657)],[16,24,32,48],["parallel","crossed"]):
        gains=[];ts=[]
        for pol in [0,1]:
            off=reflect(no,ne,pairs,mode,pol,False)
            on=reflect(no,ne,pairs,mode,pol,True)
            gains.append(np.average(on-off,weights=led))
            ts.append(np.average(1-off,weights=v)/(1-((1-no)/(1+no))**2))
        row=[name,pairs,mode,sum(np.linspace(.45,.75,7))*pairs*(1/ne+1/no)/4,min(ts),min(gains),np.mean(gains)]
        wr.writerow(row);print("ANISOTROPIC",row,flush=True)
