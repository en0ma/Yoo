import numpy as np
from scipy.linalg import expm
import csv, itertools, os
# State Ex,Ey,Hx,Hy, normalized impedance; exp(-i omega t).
def layer(e,d,w):
    a=np.array([[0,0,0,1],[0,0,-1,0],[-e[1,0],-e[1,1],0,0],[e[0,0],e[0,1],0,0]])
    return expm(2j*np.pi*d/w*a)
n=1.52
F=np.array([[1,0],[0,1],[0,-n],[n,0]])
B=F.copy(); B[2:]*=-1
def rt(M):
    x=np.linalg.solve(np.column_stack((M@B,-F)),-M@F)
    R=np.sum(abs(x[:2])**2,axis=0); T=np.sum(abs(x[2:])**2,axis=0)
    assert np.max(abs(R+T-1))<1e-5
    return R.mean(),T.mean()
assert abs(rt(layer(np.eye(2)*n*n,.5,.55))[0])<1e-10
def stack(w,ne,thick,lo,hi,hand,steps):
    M=np.eye(4,dtype=complex)
    for sign in hand:
        phi=0
        for i in range(steps):
            pitch=(lo+(hi-lo)*(i+.5)/steps)/((n+ne)/2)
            delta=sign*2*np.pi*thick/steps/pitch
            v=np.array([np.cos(phi+delta/2),np.sin(phi+delta/2)])
            M=layer(n*n*np.eye(2)+(ne*ne-n*n)*np.outer(v,v),thick/steps,w)@M
            phi+=delta
    return rt(M)[0]
os.makedirs('results',exist_ok=True)
rows=[]
for ne,d,lo,hi in itertools.product([1.65,1.75],[2,4,8],[.42,.45],[.65,.75]):
    waves=np.linspace(.4,.7,31)
    r=np.array([stack(w,ne,d,lo,hi,[1,-1],int(d*100)) for w in waves])
    weight=np.exp(-.5*((waves-.555)/.05)**2)
    led=.8*np.exp(-.5*((waves-.45)/.02)**2)+np.exp(-.5*((waves-.56)/.065)**2)
    score=np.average(r,weights=weight*led)
    rows.append([ne,d,lo,hi,score,r.min()])
with open('results/cholesteric.csv','w') as f:
    out=csv.writer(f);out.writerow(['ne','thickness_per_hand_um','lo_um','hi_um','weighted_R','min_R']);out.writerows(rows)
best=max(rows,key=lambda x:x[4])
print('GS301',len(rows),sum(r[4]>=.5 for r in rows),best,flush=True)
# convergence on best geometry
ne,d,lo,hi=best[:4]
for w in [.45,.55,.65]:
    a=stack(w,ne,d,lo,hi,[1,-1],int(d*100))
    b=stack(w,ne,d,lo,hi,[1,-1],int(d*200))
    print('CONVERGENCE',w,a,b,abs(a-b),flush=True)
