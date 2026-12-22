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
        d=None if ref else s.add_dft_fields([mp.Ex,mp.Ey,mp.Ez],freq,0,1,center=mp.Vector3(),size=mp.Vector3(p,h),yee_grid=False)
        return s,a,b,d
    s,a,b,d=setup(True)
    s.run(until_after_sources=mp.stop_when_fields_decayed(30,comp,mp.Vector3(y=.3),1e-10))
    inc=mp.get_fluxes(b)[0];data=s.get_flux_data(a);s.reset_meep()
    s,a,b,d=setup(False);s.load_minus_flux_data(a,data)
    s.run(until_after_sources=mp.stop_when_fields_decayed(30,comp,mp.Vector3(y=.3),1e-10))
    out=np.array([-mp.get_fluxes(a)[0]/inc,mp.get_fluxes(b)[0]/inc])
    x,y,z,weights=s.get_array_metadata(dft_cell=d)
    fields=[np.asarray(s.get_dft_array(d,c,0)) for c in [mp.Ex,mp.Ey,mp.Ez]]
    intensity=sum(abs(v)**2 for v in fields)
    mask=np.abs(np.asarray(x))>p*fill/2
    mask=mask[:,None]
    # Meep DFT flux convention omits the common time-average factor 1/2.
    direct=2*np.pi*freq*eps.imag*np.sum(intensity*weights*mask)/inc
    s.reset_meep()
    return out,float(direct)
Path("results").mkdir(exist_ok=True)
with open("results/direct_absorption.csv","w",newline="") as f:
    wr=csv.writer(f);wr.writerow(["n","period","height","fill","wavelength","pol","resolution","k","R","T","A_balance","A_direct","A_rcwa"])
    for n,p,h,fill in [(1.52,.12,.12,0.),(2.,.08,.02,.2)]:
        for pol in [0,1]:
            for k in [.01,.0001]:
                ref=rcwa(n,p,h,fill,.55,pol,k,41)
                for res in [200,400]:
                    v,a=fdtd(n,p,h,fill,.55,pol,k,res)
                    row=[n,p,h,fill,.55,pol,res,k,*v,1-v.sum(),a,1-ref.sum()]
                    wr.writerow(row);f.flush();print("DIRECT_ABSORPTION",row,flush=True)
