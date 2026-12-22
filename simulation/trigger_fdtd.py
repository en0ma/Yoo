"""2D periodic normal-incidence cross-check; single-frequency conductivity."""
import csv
from pathlib import Path
import numpy as np
import meep as mp
import grcwa
def rcwa(n,p,h,fill,w,pol,k,ng):
    o=grcwa.obj(ng,[p,0],[0,p/8],1/w,0,0,verbose=0)
    o.Add_LayerUniform(0,1)
    o.Add_LayerGrid(h,128,64)
    o.Add_LayerUniform(0,1.52**2)
    o.Init_Setup(Gmethod=0)
    x=(np.arange(128)+.5)/128
    e=np.where(x<fill,n*n,(1.52+1j*k)**2)
    o.GridLayer_geteps(np.repeat(e[:,None],64,axis=1).ravel())
    o.MakeExcitationPlanewave(int(pol==0),0,int(pol==1),0,order=0)
    return np.array(o.RT_Solve(normalize=1),float)
def fdtd(n,p,h,fill,w,pol,k,res):
    freq=1/w
    comp=mp.Hz if pol==0 else mp.Ez
    eps=(1.52+1j*k)**2
    host=mp.Medium(epsilon=eps.real,D_conductivity=2*np.pi*freq*eps.imag/eps.real)
    cell=mp.Vector3(p,4+h)
    def setup(ref):
        geo=[] if ref else [
            mp.Block(center=mp.Vector3(y=1.1+h/2),size=mp.Vector3(mp.inf,2.2,mp.inf),material=mp.Medium(index=1.52)),
            mp.Block(size=mp.Vector3(mp.inf,h,mp.inf),material=host),
            mp.Block(size=mp.Vector3(p*fill,h,mp.inf),material=mp.Medium(index=n))]
        s=mp.Simulation(cell_size=cell,dimensions=2,resolution=res,boundary_layers=[mp.PML(.7,direction=mp.Y)],k_point=mp.Vector3(),geometry=geo,sources=[mp.Source(mp.GaussianSource(freq,fwidth=.2*freq),component=comp,center=mp.Vector3(y=-h/2-.9),size=mp.Vector3(p))])
        a=s.add_flux(freq,0,1,mp.FluxRegion(center=mp.Vector3(y=-h/2-.5),size=mp.Vector3(p)))
        b=s.add_flux(freq,0,1,mp.FluxRegion(center=mp.Vector3(y=h/2+.5),size=mp.Vector3(p)))
        return s,a,b
    s,a,b=setup(True)
    s.run(until_after_sources=mp.stop_when_fields_decayed(30,comp,mp.Vector3(y=.3),1e-10))
    inc=mp.get_fluxes(b)[0];data=s.get_flux_data(a);s.reset_meep()
    s,a,b=setup(False);s.load_minus_flux_data(a,data)
    s.run(until_after_sources=mp.stop_when_fields_decayed(30,comp,mp.Vector3(y=.3),1e-10))
    out=np.array([-mp.get_fluxes(a)[0]/inc,mp.get_fluxes(b)[0]/inc]);s.reset_meep()
    return out
Path("results").mkdir(exist_ok=True)
with open("results/trigger_fdtd_corrected.csv","w",newline="") as f:
    wr=csv.writer(f);wr.writerow(["n","period","height","fill","wavelength","pol","resolution","R_fdtd","T_fdtd","A_fdtd","R_rcwa","T_rcwa","A_rcwa","A_error"])
    for n,p,h,fill in [(2.,.12,.12,.5),(2.4,.15,.18,.5)]:
        for w in [.45,.55,.65]:
            for pol in [0,1]:
                ref=rcwa(n,p,h,fill,w,pol,.0001,41)
                for res in [200,400]:
                    v=fdtd(n,p,h,fill,w,pol,.0001,res)
                    a=1-v.sum();b=1-ref.sum()
                    row=[n,p,h,fill,w,pol,res,*v,a,*ref,b,abs(a-b)]
                    wr.writerow(row);f.flush();print("TRIGGER_FDTD_CORRECTED",row,flush=True)
