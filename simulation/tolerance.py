"""Vectorized exact stratified optics, synthetic spectra, no activation mechanism."""
import numpy as np
import csv
from itertools import product
from pathlib import Path
w=np.linspace(.38,.78,201)
v=np.exp(-.5*((w-.555)/.05)**2)
led=np.exp(-.5*((w-.45)/.015)**2)+np.exp(-.5*((w-.56)/.065)**2)
hal=w**-5/np.expm1(14387.77/(3200*w))
hid=sum(np.exp(-.5*((w-c)/.012)**2) for c in [.44,.49,.55,.59,.62])
weights=[v*s for s in [led,hal,hid]]
def calc(a,pol,host,pairs,err=0):
    s=np.sin(np.deg2rad(a))
    def q(n):
        c=np.sqrt(1-(s/n)**2)
        return n*c if pol==0 else n/c
    m=np.broadcast_to(np.eye(2,dtype=complex),(len(w),2,2)).copy()
    for c in np.linspace(.45,.75,7):
        for _ in range(pairs):
            for n,d in [(host,c/(4*1.72)),(1.52,c/(4*1.52))]:
                p=2*np.pi*n*d*(1+err)*np.sqrt(1-(s/n)**2)/w
                z=q(n);co=np.cos(p);si=1j*np.sin(p)
                mat=np.stack([co,si/z,si*z,co],axis=-1).reshape(-1,2,2)
                m=m@mat
    y=(m[:,1,0]+q(1.52)*m[:,1,1])/(m[:,0,0]+q(1.52)*m[:,0,1])
    return abs((q(1)-y)/(q(1)+y))**2
Path("results").mkdir(exist_ok=True)
with open("results/tolerance.csv","w",newline="") as f:
    wr=csv.writer(f);wr.writerow(["pairs","off_index","on_index","thickness_error","max_angle","min_relative_T","min_added_LED","min_added_halogen","min_added_HID"])
    for pairs,off,on,err in product([16,24],[1.51,1.52,1.53],[1.57,1.62,1.67,1.72,1.77],[-.02,0,.02]):
        rows=[]
        for a in [0,15,30,45,60,75]:
            for pol in [0,1]:
                r0=calc(a,pol,off,pairs,err);r1=calc(a,pol,on,pairs,err)
                base=calc(a,pol,1.52,1)
                rows.append([np.average(1-r0,weights=v)/np.average(1-base,weights=v),*[np.average(r1-r0,weights=x) for x in weights]])
            if a in [60,75]:
                row=[pairs,off,on,err,a,*np.min(rows,axis=0)]
                wr.writerow(row)
                if off==1.52 and err==0:print("TOLERANCE",row,flush=True)
