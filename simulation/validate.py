"""Normal-incidence FDTD cross-check, finite grid convergence; no chemical model."""
import csv
import numpy as np
import meep as mp
from pathlib import Path
centers=np.linspace(.45,.75,7)
def layers(pairs,host):
    return [(d,n) for c in centers for _ in range(pairs) for d,n in [(c/(4*1.72),host),(c/(4*1.52),1.52)]]
def exact(w,ls):
    m=np.eye(2,dtype=complex)
    for d,n in ls:
        p=2*np.pi*n*d/w
        m=m@np.array([[np.cos(p),1j*np.sin(p)/n],[1j*n*np.sin(p),np.cos(p)]])
    y=(m[1,0]+1.52*m[1,1])/(m[0,0]+1.52*m[0,1])
    return abs((1-y)/(1+y))**2
def run(ls,res,reference=False):
    length=sum(d for d,n in ls)
    cell=length+8
    start=-length/2
    geo=[]
    if not reference:
        z=start
        for d,n in ls:
            geo.append(mp.Block(center=mp.Vector3(z=z+d/2),size=mp.Vector3(mp.inf,mp.inf,d),material=mp.Medium(index=n)))
            z+=d
        geo.append(mp.Block(center=mp.Vector3(z=length/2+2),size=mp.Vector3(mp.inf,mp.inf,4),material=mp.Medium(index=1.52)))
    sim=mp.Simulation(cell_size=mp.Vector3(0,0,cell),dimensions=1,resolution=res,boundary_layers=[mp.PML(1)],geometry=geo,sources=[mp.Source(mp.GaussianSource(1.95,fwidth=.9),component=mp.Ex,center=mp.Vector3(z=start-2.5))])
    r=sim.add_flux(1.95,.9,19,mp.FluxRegion(center=mp.Vector3(z=start-1.5)))
    t=sim.add_flux(1.95,.9,19,mp.FluxRegion(center=mp.Vector3(z=length/2+1.5)))
    return sim,r,t
Path("results").mkdir(exist_ok=True)
with open("results/fdtd_validation.csv","w",newline="") as f:
    wr=csv.writer(f);wr.writerow(["pairs","host","resolution","wavelength_um","R_fdtd","T_fdtd","R_exact","abs_error"])
    for pairs,host,res in [(16,1.52,150),(16,1.72,150),(16,1.72,300),(24,1.72,150)]:
        ls=layers(pairs,host)
        sim,r,t=run(ls,res,True)
        sim.run(until_after_sources=mp.stop_when_fields_decayed(50,mp.Ex,mp.Vector3(z=0),1e-9))
        inc=np.array(mp.get_fluxes(t));data=sim.get_flux_data(r);sim.reset_meep()
        sim,r,t=run(ls,res)
        sim.load_minus_flux_data(r,data)
        sim.run(until_after_sources=mp.stop_when_fields_decayed(100,mp.Ex,mp.Vector3(z=0),1e-9))
        R=-np.array(mp.get_fluxes(r))/inc;T=np.array(mp.get_fluxes(t))/inc
        w=1/np.array(mp.get_flux_freqs(r));e=np.array([exact(x,ls) for x in w])
        for row in zip(w,R,T,e,abs(R-e)):wr.writerow([pairs,host,res,*row])
        f.flush();print("FDTD_CHECK",pairs,host,res,"max_error",max(abs(R-e)),"max_energy_error",max(abs(R+T-1)),flush=True)
        sim.reset_meep()
