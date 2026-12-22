"""Lossless dielectric slab benchmarks; not a validated windscreen design."""
import csv
from pathlib import Path
import numpy as np
import grcwa
import meep as mp

out = Path("results")
out.mkdir(exist_ok=True)
rows = []
def record(engine, wavelength, R, T, expected):
    rows.append([engine, wavelength, float(R), float(T), float(expected)])
    with (out / "benchmarks.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["engine", "wavelength_um", "R", "T", "analytic_R"])
        w.writerows(rows)
    assert abs(R + T - 1) < 0.03, (engine, R, T)
    assert abs(R - expected) < 0.03, (engine, R, expected)

def analytic(wavelength):
    r = ((1 - 1.5)/(1 + 1.5))**2
    s = np.sin(2*np.pi*1.5*0.2/wavelength)**2
    return 4*r*s/((1-r)**2+4*r*s)

for wavelength in np.linspace(0.4, 0.7, 31):
    obj = grcwa.obj(9, [0.2,0], [0,0.2], 1/wavelength, 0, 0, verbose=0)
    obj.Add_LayerUniform(0, 1)
    obj.Add_LayerUniform(0.2, 2.25)
    obj.Add_LayerUniform(0, 1)
    obj.Init_Setup()
    obj.MakeExcitationPlanewave(1, 0, 0, 0, order=0)
    R,T = obj.RT_Solve(normalize=1)
    record("RCWA", wavelength, R,T,analytic(wavelength))

def fdtd(slab):
    sim = mp.Simulation(cell_size=mp.Vector3(0,0,6),
        dimensions=1, resolution=100,
        boundary_layers=[mp.PML(1)],
        geometry=[mp.Block(size=mp.Vector3(mp.inf,mp.inf,0.2),
            material=mp.Medium(index=1.5))] if slab else [],
        sources=[mp.Source(mp.GaussianSource(1/0.55,fwidth=0.8),
            component=mp.Ex, center=mp.Vector3(z=-1.5))])
    refl = sim.add_flux(1/0.55,0,1,mp.FluxRegion(center=mp.Vector3(z=-1)))
    tran = sim.add_flux(1/0.55,0,1,mp.FluxRegion(center=mp.Vector3(z=1)))
    return sim,refl,tran
sim,r,t=fdtd(False)
sim.run(until_after_sources=mp.stop_when_fields_decayed(20,mp.Ex,mp.Vector3(z=1),1e-8))
incident=mp.get_fluxes(t)[0]
data=sim.get_flux_data(r)
sim.reset_meep()
sim,r,t=fdtd(True)
sim.load_minus_flux_data(r,data)
sim.run(until_after_sources=mp.stop_when_fields_decayed(20,mp.Ex,mp.Vector3(z=1),1e-8))
record("FDTD",0.55,-mp.get_fluxes(r)[0]/incident,mp.get_fluxes(t)[0]/incident,analytic(0.55))
print("Both electromagnetic benchmarks passed.")
