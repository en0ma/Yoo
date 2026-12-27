"""V38: finite-aperture discrimination, passive nonlinear router and force switch.
No material/vehicle qualification. NumPy only. Power-normalized optical ports.
"""
import argparse
import itertools
import json
import math
from pathlib import Path
import numpy as np

C=299792458.
KB=1.380649e-23
T_HOT=358.15
WL=np.array([400.,450.,550.,650.,700.])*1e-9
LUX=10.
IRR=LUX/300.
RMIN=.5
TMIN=.95
OMEGA90=3.889720169867429 # (1+x)exp(-x)=.1


def gauss_samples(sigma, n=41):
    """Truncated Gaussian quadrature in standardized transverse direction."""
    x=np.linspace(-4,4,n)
    w=np.exp(-x*x/2)
    w[[0,-1]]*=.5
    return x*sigma,w/w.sum()


def pupil(wl,L,center,sigma,n=128,offset=0.,samples=41):
    """1D finite square-pupil factor, orthogonal DFT channels.
    center/sigma are transverse direction cosines, not angles.
    offset is fractional Fourier bin, not adaptive to illumination.
    """
    q,w=gauss_samples(sigma,samples)
    pos=(np.arange(n)-(n-1)/2)*L/n
    x=np.exp(2j*np.pi*(center+q[:,None])*pos/wl)/np.sqrt(n)
    carrier=np.exp(-2j*np.pi*offset*pos/L)
    v=np.fft.fft(x*carrier,norm='ortho',axis=1)
    return v,w


def covariance(v,w):
    return (v.T*w)@v.conj()


def discrimination_bound(g,b,max_b=.05,iterations=60):
    """Dual bound on Tr(E g), 0<=E<=I and Tr(E b)<=max_b.
    g,b trace-one positive covariance matrices. Return certified sampled dual
    upper bound and a feasible lower bound by convex interpolation of effects.
    """
    if not 0 < max_b < 1: raise ValueError("invalid budget")
    def calc(lam):
        eig,vec=np.linalg.eigh(g-lam*b)
        V=vec[:,eig>0]
        if V.shape[1]:
            # trace against positive projector, no artificial negative probabilities
            bg=float(np.trace(V.conj().T@b@V).real)
            gl=float(np.trace(V.conj().T@g@V).real)
        else: bg=gl=0.
        return bg,gl,float(lam*max_b+np.maximum(eig,0.).sum())
    lo,hi=0.,1./max_b+1
    low=calc(lo); high=calc(hi)
    if low[0]<=max_b:return dict(upper=min(1.,low[2]),lower=low[1],gap=max(0.,low[2]-low[1]))
    if high[0]>max_b+1e-10: raise RuntimeError("dual bracket")
    best=min(low[2],high[2])
    for _ in range(iterations):
        mid=(lo+hi)/2
        r=calc(mid)
        best=min(best,r[2])
        if r[0]>max_b:lo=mid;low=r
        else:hi=mid;high=r
    weight=np.clip((max_b-high[0])/max(low[0]-high[0],1e-300),0,1)
    lower=weight*low[1]+(1-weight)*high[1]
    return dict(upper=min(1.,best),lower=float(lower),gap=max(0.,best-lower))


def bound_case(wl,L,sigdeg,sepdeg,angle=0.,n=None):
    """Gaussian angular spectrum integrated analytically over transverse q.
    Numerical midpoint quadrature of the finite pupil coherence operator.
    Orthogonal y state common, so it does not improve discrimination.
    Gaussian in transverse direction cosine, paraxial about each center.
    """
    theta=np.deg2rad(angle)
    sigma=np.cos(theta)*np.deg2rad(sigdeg)
    sep=np.sin(theta+np.deg2rad(sepdeg))-np.sin(theta)
    if n is None:
        n=max(64, int(np.ceil(4*L*(abs(sep)+5*sigma)/wl))+8)
    x=(np.arange(n)-(n-1)/2)*L/n
    dx=x[:,None]-x[None,:]
    g=np.exp(-.5*(2*np.pi*sigma*dx/wl)**2)/n
    b=g*np.exp(2j*np.pi*sep*dx/wl)
    # Compress numerical null modes only; trace loss correction conservatively
    # covers the sample operator, not continuum quadrature error.
    eig,u=np.linalg.eigh(g+b)
    keep=eig>1e-13
    q=u[:,keep]
    gg=q.conj().T@g@q; bb=q.conj().T@b@q
    result=discrimination_bound(gg,bb)
    omitted=float(np.maximum(eig[~keep],0.).sum())
    correction=44*math.sqrt(omitted)
    result['upper']=min(1.,result['upper']+correction)
    result['gap']=max(0.,result['upper']-result['lower'])
    result['pupil_samples']=n
    return result


def modal_weights(wl,L,sigdeg,sepdeg,angle,offset,samples=81):
    theta=np.deg2rad(angle)
    sigma_x=np.cos(theta)*np.deg2rad(sigdeg)
    sigma_y=np.deg2rad(sigdeg)
    sep=np.sin(theta+np.deg2rad(sepdeg))-np.sin(theta)
    vg,w=pupil(wl,L,0.,sigma_x,offset=offset,samples=samples)
    vb,_=pupil(wl,L,sep,sigma_x,offset=offset,samples=samples)
    vy,wy=pupil(wl,L,0.,sigma_y,offset=offset,samples=samples)
    G=abs(vg)**2;B=abs(vb)**2;Y=abs(vy)**2
    pg=np.outer(w@G,wy@Y);pb=np.outer(w@B,wy@Y)
    return pg,pb,G,B,Y,w,wy


def router_amplitudes(phase,loss_power=1.):
    """Frozen reciprocal unitary two-port hybrid, one arm has phase.
    Identical power loss on both arms. Outputs are through/rejection ports;
    actual free-space specular return requires a separate reciprocal relay.
    """
    if not 0<=loss_power<=1:raise ValueError("loss out of range")
    z=np.exp(1j*phase)
    return np.sqrt(loss_power)*(1+z)/2,np.sqrt(loss_power)*(1-z)/2


def modal_match(amplitude, X,Y,w,wy):
    # For each independently incident angular ray, desired output is its
    # exact corresponding pupil mode, not merely power in generic output.
    return float(w@abs(X@amplitude@Y.T)**2@wy)


def network(weights, phase550,ratio,pooled,loss_power=1.,weights_spectral=None, cold=False):
    """Quasi-static, intensity-averaged phase; no FWM or frequency conversion.
    Each spectral bin owns fixed fraction of total incident power. In pooled
    model perfect wavelength registration is granted; isolated bins split
    power. Calculate simultaneous glare/background from the same phase.
    phase550 is phase at 550 nm for all power in one channel at unity drive.
    """
    f=np.ones(len(weights))/len(weights) if weights_spectral is None else np.array(weights_spectral)
    if not np.isclose(f.sum(),1.) or np.any(f<0):raise ValueError("power fractions")
    incident=[f[i]*((0 if cold else w[0])+ratio*w[1]) for i,w in enumerate(weights)]
    pool=sum(incident)
    rg=[];tb=[];rmatch=[];tmatch=[];closure=[]
    for i,(pg,pb,G,B,Y,w,wy) in enumerate(weights):
        phase=phase550*550e-9/WL[i]*(pool if pooled else incident[i])
        t,r=router_amplitudes(phase,loss_power)
        rg.append(0. if cold else float(np.sum(pg*abs(r)**2)))
        tb.append(float(np.sum(pb*abs(t)**2)))
        rmatch.append(0. if cold else modal_match(r,G,Y,w,wy))
        tmatch.append(modal_match(t,B,Y,w,wy))
        closure.append(float(np.max(abs(abs(t)**2+abs(r)**2-loss_power))))
    return dict(min_R_total=min(rg),min_R_matched=min(rmatch),
                min_T_background=min(tb),min_T_matched=min(tmatch),
                max_energy_error=max(closure),max_absorption=1-loss_power,
                mean_R_total=float(f@rg),mean_T_background=float(f@tb))


def phase_budget(n2,length,slow,area_eff,power,loss_db_m=0.,wl=550e-9):
    """One 50:50 split; slow^2 is optimistic overlap/energy enhancement.
    Loss reduces the nonlinear effective length and transmitted power.
    """
    a=loss_db_m*math.log(10)/10
    le=length if a==0 else -math.expm1(-a*length)/a
    return 2*np.pi/wl*n2*slow**2*le*power/(2*area_eff),math.exp(-a*length)


def delay_order(length,slow,n=2.):
    """Number of first-order all-pass poles needed for *excess* delay over
    full band, if delay is synthesized solely by such poles (not a general
    geometry-independent theorem). B is ordinary frequency in Hz.
    """
    bandwidth=C*(1/WL[0]-1/WL[-1])
    delay=n*length*max(0,slow-1)/C
    return delay,math.ceil(bandwidth*delay)


def thermal_mzi(phase_mean):
    """Exact mean rejected POWER for exponential single-mode intensity,
    R=E[I sin²(phi*I/(2 meanI))]/meanI. Phase mean is dimensionless."""
    return .5*(1-(1-phase_mean**2)/(1+phase_mean**2)**2)


def thermal_coherent_fraction(phase_mean):
    """Power in first-order field correlation with incident stochastic field.
    Not total specular power: temporal reshaping is counted separately.
    """
    return abs((1-(1-1j*phase_mean)**-2)/2)**2


def thermal_simultaneous_demo():
    """Independent same-mode circular Gaussian sources: nonlinear response
    sees their sum. Monte Carlo checks total energy and equal field gains.
    Fixed RNG for reproducibility, no source attribution to individual photons.
    """
    rng=np.random.default_rng(380)
    p=(rng.normal(size=200000)+1j*rng.normal(size=200000))/np.sqrt(2)
    b=.1*(rng.normal(size=200000)+1j*rng.normal(size=200000))/np.sqrt(2)
    z=p+b
    phi=np.sqrt(3)*abs(z)**2/1.01
    t,r=router_amplitudes(phi)
    y=t*z; rejected=r*z
    return dict(mean_total_R=float(np.vdot(rejected,rejected).real/np.vdot(z,z).real),
        glare_correlated_T=float(abs(np.vdot(p,y)/np.vdot(p,p))**2),
        background_correlated_T=float(abs(np.vdot(b,y)/np.vdot(b,b))**2),
        energy_error=float(np.max(abs(abs(y)**2+abs(rejected)**2-abs(z)**2))),
        theoretical_R=thermal_mzi(np.sqrt(3)),
        theoretical_same_mode_correlated_T=float(abs((1+(1-1j*np.sqrt(3))**-2)/2)**2))


def mechanical(area,rho,enhancement,wl=700e-9):
    """Optimistic radiation pressure on one lossless collective mechanical mode.
    Grant full incident power and 2P/c times enhancement internal force,
    cold phase=0, displacement phase 4pi*x/wl. Critically damped response.
    """
    force=2*IRR*area/C*enhancement
    x=wl/8
    # k must be low enough to reach pi/2, but high enough to suppress thermal
    # fluctuations and meet a 90% population-style response in 10 ms.
    kmax=force/x
    # Shortest wavelength sets worst weak phase/noise; at ratio .1
    # the background-only equilibrium displacement is .1 of bright target.
    weak_phase=4*math.pi*.1*x/WL[0]
    varmax=-2*math.log(.9/math.cos(weak_phase))
    kthermal=KB*T_HOT*(4*math.pi/WL[0])**2/varmax
    ktiming=rho*area*(OMEGA90/.01)**2
    kmin=max(kthermal,ktiming)
    sigma2=KB*T_HOT*(4*math.pi/WL[0])**2/kmax
    coldT=.5*(1+math.cos(weak_phase)*math.exp(-sigma2/2))
    t90=OMEGA90*math.sqrt(rho*area/kmax)
    return dict(area_m2=area,areal_mass_kg_m2=rho,force_enhancement=enhancement,
                force_N=force,k_max_N_m=kmax,k_thermal_N_m=kthermal,k_timing_N_m=ktiming,
                deficit=kmin/kmax,cold_T_at_target_k=coldT,t90_s=t90,
                necessary_pass=bool(kmax>=kmin),
                # Conditional only: if one mm round-trip scale realizes the
                # internal force by recirculation, estimate required all-pass
                # order from additional delay across full visible bandwidth.
                recirculation_order_1mm=math.ceil(max(0,enhancement-1)*.002/C*C*(1/WL[0]-1/WL[-1])))


def run():
    bounds=[]
    for wl,L,sig,sep,angle in itertools.product((400e-9,550e-9,700e-9),(10e-6,100e-6,1e-3),
                                                 (.02,.1,.5),(0.,.1,.5,1.),(0.,60.)):
        out=bound_case(wl,L,sig,sep,angle)
        bounds.append(dict(wavelength_nm=wl*1e9,aperture_um=L*1e6,sigma_deg=sig,
                           separation_deg=sep,angle_deg=angle,**out,
                           necessary_pass=bool(out['upper']>=RMIN)))
    networks=[]
    # Each case is independent fixed illumination; no optimizing phase
    # separately per wavelength. Test multiple center/bin alignments.
    phases=np.geomspace(.1,64.,49)
    cache={}
    for L,sig,sep,angle,offset,ratio,pooled in itertools.product(
            (100e-6,1e-3),(.02,.1),(.1,.5),(0.,60.),(0.,.5),(.001,.1),(False,True)):
        key=(L,sig,sep,angle,offset)
        if key not in cache:
            cache.clear()
            cache[key]=[modal_weights(l,L,sig,sep,angle,offset) for l in WL]
        ws=cache[key]
        # Maximize weakest gate; use sampled phase values, not universal optimum.
        best=None; feasible=[]
        def trial(ph):
            hot=network(ws,ph,ratio,pooled)
            cold=network(ws,ph,ratio,pooled,cold=True)
            score=min(hot['min_R_matched']/RMIN,hot['min_T_matched']/TMIN,
                      cold['min_T_matched']/TMIN)
            return dict(phase550=float(ph),score=float(score),hot=hot,cold=cold)
        for ph in phases:
            row=trial(ph)
            if best is None or row['score']>best['score']:best=row
            if row['score']>=1:feasible.append(row)
        # Refine near-threshold maxima instead of interpreting a coarse
        # grid miss as proof. Still a local sampled search, not global proof.
        if best['score']>.9:
            step=(phases[1]/phases[0])
            for ph in np.geomspace(best['phase550']/step,best['phase550']*step,65):
                row=trial(ph)
                if row['score']>best['score']:best=row
                if row['score']>=1:feasible.append(row)
        min_phase=min((r['phase550'] for r in feasible),default=None)
        # Nonresonant physical normalization and optimistic slow-light.
        # Modal weights distribute the total incident aperture power; do
        # not apply per-channel radiance cap a second time here.
        physical_phase,trans=phase_budget(2.4e-19,1.,100.,(550e-9/4)**2,IRR*L**2/2)
        physically_tested=network(ws,physical_phase,ratio,pooled,trans)
        physical_cold=network(ws,physical_phase,ratio,pooled,trans,cold=True)
        physical_pass=(physically_tested['min_R_matched']>=RMIN and physically_tested['min_T_matched']>=TMIN and physical_cold['min_T_matched']>=TMIN)
        n2_at_best=2.4e-19*best['phase550']/physical_phase
        networks.append(dict(aperture_um=L*1e6,sigma_deg=sig,separation_deg=sep,
            angle_deg=angle,bin_offset=offset,background_ratio=ratio,pooled=pooled,
            best=best,min_phase=min_phase,conditional_pass=bool(feasible),
            benchmark_material_phase=physical_phase,benchmark_material=physically_tested,
            benchmark_material_cold=physical_cold,benchmark_material_pass=physical_pass,
            n2_at_best_1m_slow100=n2_at_best))
    resources=[]
    # 10 lux, full square aperture, two equal polarizations. Entire spectrum
    # granted to one pooled spatial channel up to an optical radiance cap.
    for L,sig,n2,length,slow,loss in itertools.product((100e-6,1e-3),(.02,.1),
            (2.4e-19,1e-16,1e-12),(.001,.01,1.),(1.,10.,100.),(0.,.01,1.)):
        aperture=L**2; sigma=np.deg2rad(sig)
        p=min(IRR*aperture/2,IRR*(550e-9)**2/(4*np.pi*sigma*sigma))
        aeff=(550e-9/4)**2
        phase,trans=phase_budget(n2,length,slow,aeff,p,loss)
        tau,poles_n=delay_order(length,slow)
        resources.append(dict(aperture_um=L*1e6,sigma_deg=sig,n2_m2_W=n2,length_m=length,
          slow_factor=slow,loss_db_m=loss,coupled_power_W=p,phase550=phase,transmission=trans,
          optimistic_required_n2=n2*(np.pi/2)/phase,excess_delay_s=tau,
          all_pass_order=poles_n,phase_pass=bool(phase>=np.pi/2 and trans>=TMIN)))
    mechanics=[mechanical(*a) for a in itertools.product(
        (1e-8,1e-6,1e-4,1e-2,1.),(1e-6,1e-4,1e-2),(1.,10.,100.,1e4))]
    convergence=[]
    for wl,L,sig,sep,angle in ((700e-9,1e-3,.1,.1,60.),(400e-9,1e-3,.5,1.,0.),
                              (550e-9,100e-6,.1,.1,0.),(550e-9,1e-3,.1,.5,74.5)):
        a=bound_case(wl,L,sig,sep,angle)
        b=bound_case(wl,L,sig,sep,angle,n=a['pupil_samples']*2)
        convergence.append(dict(wavelength_nm=wl*1e9,aperture_um=L*1e6,sigma_deg=sig,
            separation_deg=sep,angle_deg=angle,coarse=a,fine=b,absolute_difference=abs(a['upper']-b['upper'])))
    return dict(bounds=bounds,networks=networks,resources=resources,mechanical=mechanics,convergence=convergence,
        thermal_statistics=[dict(phase=float(p),R=thermal_mzi(p),coherent_R=thermal_coherent_fraction(p)) for p in (0.,1.,np.pi/2,np.sqrt(2),np.sqrt(3),np.pi,10.)],
        thermal_same_mode_demo=thermal_simultaneous_demo(),
        summary=dict(bounds_count=len(bounds),bounds_necessary_passes=sum(r['necessary_pass'] for r in bounds),
          max_dual_gap=max(r['gap'] for r in bounds),network_count=len(networks),
          phase_grid_points=len(phases),network_conditional_passes=sum(r['conditional_pass'] for r in networks),
          min_network_phase=min((r['min_phase'] for r in networks if r['conditional_pass']),default=None),
          benchmark_material_network_passes=sum(r['benchmark_material_pass'] for r in networks),
          resource_count=len(resources),resource_phase_passes=sum(r['phase_pass'] for r in resources),
          mechanical_count=len(mechanics),mechanical_necessary_passes=sum(r['necessary_pass'] for r in mechanics),
          qualified=0))


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    d=run()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(d,allow_nan=False,indent=2)+'\n')
    print('GS_V380',json.dumps(d['summary'],allow_nan=False))

if __name__=='__main__': main()
