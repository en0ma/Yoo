"""V39: local diagnostic models, not a material or vehicle qualification."""
import argparse
import itertools
from functools import lru_cache
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.linalg import eigh_tridiagonal
import v38_modal_architecture as v38

C,KB,IRR,WL=v38.C,v38.KB,v38.IRR,v38.WL
TEMPS=(253.15,298.15,358.15)
BAND=C*(1/WL[0]-1/WL[-1])
OMEGA=2*np.pi*C/550e-9
LOG19=math.log(19)
MZI_GATE=math.asin(math.sqrt(.5))-math.asin(math.sqrt(.05))


def amplitudes(phi,push_pull):
    if push_pull:
        return np.cos(phi/2),-1j*np.sin(phi/2)
    return v38.router_amplitudes(phi)


def optical(weights,phase,ratio,push_pull=False,achromatic=False,pooled=False,loss=1.):
    """Fixed passive phase law; achromatic and push-pull are ideal hypotheses.
    Background and glare illuminate simultaneously. Cold uses background alone.
    Power loss applied on both arms. No phase adaptation by wavelength or ray.
    """
    incident=[(w[0]+ratio*w[1])/len(weights) for w in weights]
    cold=[ratio*w[1]/len(weights) for w in weights]
    pool=sum(incident); pool_cold=sum(cold)
    out=[]
    for i,(pg,pb,G,B,Y,w,wy) in enumerate(weights):
        scale=phase*(1 if achromatic else 550e-9/WL[i])
        t,r=amplitudes(scale*(pool if pooled else incident[i]),push_pull)
        tc,rc=amplitudes(scale*(pool_cold if pooled else cold[i]),push_pull)
        t,r,tc,rc=[a*math.sqrt(loss) for a in (t,r,tc,rc)]
        out.append([v38.modal_match(r,G,Y,w,wy),v38.modal_match(t,B,Y,w,wy),
                    v38.modal_match(tc,B,Y,w,wy),float(np.sum(pg*abs(r)**2)),
                    float(np.sum(pb*abs(t)**2)),float(np.max(abs(abs(t)**2+abs(r)**2-loss)))])
    a=np.array(out)
    return dict(R=float(a[:,0].min()),T=float(a[:,1].min()),cold_T=float(a[:,2].min()),
                R_total=float(a[:,3].min()),T_total=float(a[:,4].min()),closure=float(a[:,5].max()),
                wavelengths_nm=(WL*1e9).tolist(), per_wavelength=a.tolist(),
                score=float(min(a[:,0].min()/.5,a[:,1].min()/.95,a[:,2].min()/.95)))


def optimize(weights,ratio,push_pull,achromatic,pooled=False,loss=1.):
    """Global coarse scan plus bounded local refinement of every sampled local peak."""
    def f(p):return optical(weights,p,ratio,push_pull,achromatic,pooled,loss)
    grid=np.geomspace(.1,64,43)
    scores=np.array([f(p)['score'] for p in grid])
    candidates=[(float(scores[0]),grid[0]),(float(scores[-1]),grid[-1])]
    for i in range(1,len(grid)-1):
        if scores[i]>=max(scores[i-1],scores[i+1]):
            res=minimize_scalar(lambda p:-f(p)['score'],bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-5})
            candidates.append((-res.fun,res.x))
    _,p=max(candidates)
    return dict(phase550=float(p),**f(p))


def leverage(area,rho,force_gain,lever,readout_gain=1.,temperature=358.15,mode_limited=False):
    """Coordinate x=lever*q; output force F/lever, mass m/lever².
    Drive gain and readout gain can be linked for common multipass path
    or explicitly independent. Full power to drive is an optimistic bound.
    """
    power=IRR*area if not mode_limited else min(IRR*area/2,IRR*(550e-9)**2/(4*np.pi*np.deg2rad(.02)**2))
    F=2*power/C*force_gain
    q=700e-9/(8*readout_gain*lever)
    k=F/q
    m=rho*area
    slope=4*np.pi*readout_gain*lever/WL[0]
    weak=.1*slope*q
    var=slope*slope*KB*temperature/k
    cold=.5*(1+math.cos(weak)*math.exp(-var/2))
    phase=4*np.pi*readout_gain*lever*q/WL
    sig=4*np.pi*readout_gain*lever/WL*np.sqrt(KB*temperature/k)
    omega=math.sqrt(k/m)
    def residual(t):
        z=omega*t
        return (1+z)*math.exp(-z)
    def R(frac):return .5*(1-np.cos(frac*phase)*np.exp(-sig**2/2))
    hot_R=float(np.min(R(1.1)))
    hot_10=float(np.min(R(1.1-residual(.01))))
    recover_T=float(1-np.max(R(.1+residual(.1))))
    t90=v38.OMEGA90/omega
    # optimistically apply no extra background penalty in hot state here
    return dict(area=area,rho=rho,force_gain=force_gain,lever=lever,readout_gain=readout_gain,
                T_K=temperature,mode_limited=mode_limited,power_W=power,force=F,q=q,k_input=k,k_output=k/lever**2,m_output=m/lever**2,
                work_kT=F*q/(KB*temperature),cold_T=cold,hot_R=hot_R,hot_R_10ms=hot_10,recovery_T_100ms=recover_T,t90=t90,
                necessary_pass=bool(cold>=.95 and hot_R>=.5-1e-12 and hot_10>=.5-1e-12 and recover_T>=.95 and t90<=.01))


def two_state(area,rho,force_gain,lever,readout_gain,barrier,temperature,mode_limited=False):
    """Optimistic equilibrium binary shutter: perfect cold T and hot R,
    perfectly separate useful channels. Symmetric saddle and shared attempt
    rate; barriers below zero are clipped by shifting both equally, preserving
    detailed balance. Attempt is an optimistic curvature-based frequency.
    """
    phase700=2*np.pi/(1+700/400) # equal-ripple mirror phase at band endpoints
    dx=phase700*700e-9/(4*np.pi*lever*readout_gain)
    power=IRR*area if not mode_limited else min(IRR*area/2,IRR*(550e-9)**2/(4*np.pi*np.deg2rad(.02)**2))
    work=2*power/C*force_gain*dx
    bias=work/(KB*temperature)
    # Fixed preload chosen for p_cold=.04 at hottest temperature, to leave
    # finite recovery headroom below the .05 requirement.
    # Constant background force is included in that preload.
    logodds_cold=-math.log(24)*358.15/temperature
    logodds_hot=logodds_cold+bias
    # barrier expressed in kT at Tref, fixed physical barrier across T
    B=barrier*298.15/temperature
    # quartic symmetric well curvature 32 Ebarrier/dx²; rate cap
    m=rho*area
    nu=math.sqrt(32*B*KB*temperature/(m*dx*dx))/(2*np.pi)
    def state(logodds):
        bc=B-logodds/2; bh=B+logodds/2
        correction=max(0.,-min(bc,bh))
        a=nu*math.exp(-min(745.,bc+correction))
        b=nu*math.exp(-min(745.,bh+correction))
        p=1/(1+math.exp(-max(-700.,min(700.,logodds))))
        return p,math.log(10)/max(a+b,1e-300),a,b
    pc,tc,ac,bc=state(logodds_cold);ph,th,ah,bh=state(logodds_hot)
    hot10=(ph+(pc-ph)*math.exp(-(ah+bh)*.01))*math.sin(phase700/2)**2
    cold100=pc+(ph-pc)*math.exp(-(ac+bc)*.1)
    return dict(area=area,rho=rho,force_gain=force_gain,lever=lever,readout_gain=readout_gain,
                T_K=temperature,mode_limited=mode_limited,power_W=power,barrier_kT298=barrier,work_kT=bias,attempt_Hz=nu,
                cold_p=pc,hot_p=ph,rise90_s=th,recovery90_s=tc,
                cold_rates=[ac,bc],hot_rates=[ah,bh],
                hot_R_broadband=ph*math.sin(phase700/2)**2,
                cold_T_broadband=1-pc*float(np.max(np.sin(phase700*700e-9/WL/2)**2)),
                hot_R_at_10ms=hot10,cold_p_after_100ms=cold100,
                pass_ideal=bool(hot10>=.5 and pc<=.05+1e-14 and cold100<=.05+1e-14 and th<=.01 and tc<=.1))


def quartic(a,b,h,grid=301,full=False,ymax=None):
    """Dimensionless overdamped diffusion dy=-U'(y)dt+sqrt(2)dW,
    U=a*y²/2+b*y⁴/4-h*y in kT. Reflecting finite grid.
    Reversible nearest-neighbor generator, exact discrete Boltzmann state.
    Symmetric similarity transform allows eigenmode-resolved relaxation.
    """
    if b<=0:raise ValueError('confinement required')
    if ymax is None:ymax=max(4.,2*math.sqrt(max(0.,-a)/b),2*(abs(h)/b)**(1/3))
    y=np.linspace(-ymax,ymax,grid);dy=y[1]-y[0]
    U=.5*a*y*y+.25*b*y**4-h*y
    p=np.exp(-(U-U.min()));p/=p.sum()
    du=np.diff(U)
    # stable Scharfetter-Gummel rates: z/expm1(z)
    def bern(z):
        ans=np.ones_like(z);mask=abs(z)>1e-8
        ans[mask]=z[mask]/np.expm1(np.clip(z[mask],-700,700))
        ans[~mask]=1-z[~mask]/2
        return ans/dy**2
    f=bern(du);r=bern(-du)
    diag=np.zeros(grid);diag[:-1]+=f;diag[1:]+=r
    off=-np.sqrt(f*r)
    ev,vec=(eigh_tridiagonal(diag,off) if full else eigh_tridiagonal(diag,off,select='i',select_range=(0,min(30,grid-1))))
    return dict(y=y,p=p,mean=float(p@y),var=float(p@(y*y)-(p@y)**2),
                gap=float(max(0,ev[1])),gap_resolved=bool(ev[1]>100*np.finfo(float).eps*max(diag)),edge=float(p[0]+p[-1]),
                balance=float(np.max(abs(p[:-1]*f-p[1:]*r))),eig=ev,vec=vec)


def critical_scan():
    rows=[]
    # a varies from convex to soft mode to pre-buckled; b regularizes divergence.
    # Dimensional mapping t0=gamma*q0²/kT, choosing damping >= critical
    # at reference curvature kT/q0² and 10x that (overdamped reference).
    area=1e-6;rho=1e-6;q0=700e-9/8;mass=area*rho
    for T,a,b,G in itertools.product(TEMPS,(8.,2.,.5,0.,-2.,-8.,-16.),(1.,4.),(1.,100.,1e4)):
        F=2*IRR*area/C*G
        h=F*q0/(KB*T)
        if h>100:continue
        cold=quartic(a,b,.1*h)
        hot=quartic(a,b,1.1*h)
        # Phase baseline calibrated to cold mean (optimistic at each temp).
        def reflected(st):
            phases=4*np.pi*q0*(st['y']-cold['mean'])[:,None]/WL
            return st['p']@np.sin(phases/2)**2
        R_hot=reflected(hot);R_cold=reflected(cold)
        gamma=20*math.sqrt(mass*KB*T/q0**2)
        t0=gamma*q0*q0/(KB*T)
        # gap time is asymptotic spectral diagnostic, NOT first-passage or
        # a guaranteed step settling time for an arbitrary observable.
        rows.append(dict(T_K=T,a=a,b=b,force_gain=G,dimensionless_h=h,
            cold_variance=cold['var'],hot_variance=hot['var'],mean_shift=hot['mean']-cold['mean'],
            cold_T=float(1-max(R_cold)),hot_R=float(min(R_hot)),
            cold_gap=cold['gap'],hot_gap=hot['gap'],t0_s=t0,
            cold_gap90_s=math.log(10)*t0/cold['gap'] if cold['gap_resolved'] else None,
            hot_gap90_s=math.log(10)*t0/hot['gap'] if hot['gap_resolved'] else None,
            cold_gap_resolved=cold['gap_resolved'],hot_gap_resolved=hot['gap_resolved'],
            edge=max(cold['edge'],hot['edge']),balance=max(cold['balance'],hot['balance'])))
    return rows


def step_quartic():
    """Exact finite-grid reversible master-equation time series for selected
    soft and pre-buckled cases. Cold -> illuminated -> cold, fixed bias.
    Dimensionless rates mapped through explicitly assumed viscous damping.
    """
    rows=[];T=358.15;mass=1e-12;q0=700e-9/8
    gamma=20*math.sqrt(mass*KB*T/q0**2);t0=gamma*q0*q0/(KB*T)
    times=[0.,1e-4,1e-3,.01,.1,1.]
    for a,h in itertools.product((2.,0.,-2.,-8.),(.1,1.)):
        ymax=max(4.,2*math.sqrt(max(0.,-a)),2*(1.1*h)**(1/3))
        cold=quartic(a,1.,.1*h,full=True,ymax=ymax)
        hot=quartic(a,1.,1.1*h,full=True,ymax=ymax)
        obs=np.sin(2*np.pi*q0*(cold['y']-cold['mean'])[:,None]/WL)**2
        def evolve(initial,target,t):
            root=np.sqrt(target['p']);vec=target['vec']
            z=vec.T@(initial/root)
            return root*(vec@(z*np.exp(-np.maximum(0,target['eig'])*t/t0)))
        p10=evolve(cold['p'],hot,.01)
        data=[]
        for t in times:
            p=evolve(cold['p'],hot,t);q=evolve(p10,cold,t)
            data.append(dict(time_s=t,rise_R=(p@obs).tolist(),recovery_T=(1-q@obs).tolist(),
                norm_error=float(max(abs(p.sum()-1),abs(q.sum()-1))),
                min_probability=float(min(p.min(),q.min()))))
        rows.append(dict(a=a,h=h,t0_s=t0,drive_10ms=True,series=data))
    return rows

@lru_cache(maxsize=128)
def rank_moments(Lx,Ly,sigma,sep,angle,misalign):
    theta=np.deg2rad(angle)
    sx=np.cos(theta)*np.deg2rad(sigma);sy=np.deg2rad(sigma)
    sepq=np.sin(theta+np.deg2rad(sep))-np.sin(theta)
    delta=np.sin(theta+np.deg2rad(misalign))-np.sin(theta)
    q,w=v38.gauss_samples(1.,121)
    data=[]
    for lam in WL:
        py=np.sinc(Ly*q*sy/lam)**2
        pg=np.sinc(Lx*(q*sx+delta)/lam)**2
        pb=np.sinc(Lx*(q*sx+delta+sepq)/lam)**2
        G=float((w@pg)*(w@py));B=float((w@pb)*(w@py))
        G2=float((w@(pg**2))*(w@(py**2)));B2=float((w@(pb**2))*(w@(py**2)))
        data.append((G,B,G2,B2))
    return data


def rank_one_model(Lx,Ly,sigma,sep,angle,misalign,ratio,phase,push,achromatic):
    """Reciprocal ideal projector onto one fixed plane-wave pupil mode.
    The complement is transmitted untouched. Projection is not a physical
    sorter design; a fixed bank would require orthogonality/crosstalk audit.
    """
    data=[]
    for lam,(G,B,G2,B2) in zip(WL,rank_moments(Lx,Ly,sigma,sep,angle,misalign)):
        scale=phase*(1 if achromatic else 550e-9/lam)/len(WL)
        t,r=amplitudes(scale*(G+ratio*B),push)
        tc,_=amplitudes(scale*ratio*B,push)
        R=float(abs(r)**2*G2)
        T=float(1+2*np.real(t-1)*B+abs(t-1)**2*B2)
        Tc=float(1+2*np.real(tc-1)*B+abs(tc-1)**2*B2)
        data.append((R,T,Tc,G,B))
    a=np.array(data)
    R,T,Tc=a[:,:3].min(axis=0)
    return dict(R=float(R),T=float(T),cold_T=float(Tc),
                score=float(min(R/.5,T/.95,Tc/.95)),
                projection_G_min=float(a[:,3].min()),projection_B_max=float(a[:,4].max()))


def rank_scan():
    rows=[]
    # Fixed geometry and one selected center per row. Test angular misregistration.
    for Lx,Ly,ratio,push,ach,angle,mis in itertools.product(
        (60.,100.,160.),(30.,100.),(.001,.1),(False,True),(False,True),(0.,60.,74.5),(0.,.02)):
        args=(Lx*1e-6,Ly*1e-6,.02,.5,angle,mis,ratio)
        def f(p):return rank_one_model(*args,p,push,ach)
        grid=np.geomspace(.1,64,31)
        scores=[f(p)['score'] for p in grid]
        best= max(zip(scores,grid))
        for i in range(1,len(grid)-1):
            if scores[i]>=max(scores[i-1],scores[i+1]):
                res=minimize_scalar(lambda p:-f(p)['score'],bounds=(grid[i-1],grid[i+1]),method='bounded')
                best=max(best,(-res.fun,res.x))
        phase=float(best[1]);r=f(phase)
        reference,_=v38.phase_budget(2.4e-19,1.,100.,(550e-9/4)**2,IRR*Lx*Ly*1e-12/2)
        rows.append(dict(Lx_um=Lx,Ly_um=Ly,ratio=ratio,push_pull=push,achromatic=ach,
            angle_deg=angle,misalignment_deg=mis,phase550=phase,**r,
            conditional_pass=r['score']>=1,reference_R=f(reference)['R'],required_n2=2.4e-19*phase/reference))
    return rows

def dense_validate(optical_rows,rank_rows):
    """Probe held-fixed five-bin drive on a 10 nm wavelength mesh.
    Each probe uses nearest nominal bin's phase-setting power, not extra
    optical power. Ideal dispersion registration within a bin is assumed.
    This is a diagnostic for interpolation, not a continuous-band proof.
    """
    wavelengths=np.linspace(400e-9,700e-9,31)
    @lru_cache(maxsize=16)
    def weight_set(L,sig,sep,ang,off):
        return ([v38.modal_weights(l,L*1e-6,sig,sep,ang,off) for l in WL],
                [v38.modal_weights(l,L*1e-6,sig,sep,ang,off) for l in wavelengths])
    out=[]
    for r in optical_rows:
        if not r['conditional_pass']:continue
        base,probes=weight_set(r['L_um'],r['sigma_deg'],r['separation_deg'],r['angle_deg'],r['offset'])
        vals=[]
        for lam,w in zip(wavelengths,probes):
            j=int(np.argmin(abs(WL-lam)))
            pg,pb,*_=base[j];G,B,Y,wx,wy=w[2:]
            scale=r['phase550']*(1 if r['achromatic'] else 550e-9/lam)/len(WL)
            t,z=amplitudes(scale*(pg+r['ratio']*pb),r['push_pull'])
            tc,_=amplitudes(scale*r['ratio']*pb,r['push_pull'])
            vals.append([v38.modal_match(z,G,Y,wx,wy),v38.modal_match(t,B,Y,wx,wy),v38.modal_match(tc,B,Y,wx,wy)])
        a=np.min(vals,axis=0)
        out.append(dict(model='DFT',geometry={k:r[k] for k in ('L_um','sigma_deg','separation_deg','angle_deg','offset','ratio','push_pull','achromatic')},
                        phase550=r['phase550'],R=float(a[0]),T=float(a[1]),cold_T=float(a[2]),
                        pass_dense=bool(a[0]>=.5 and min(a[1:])>=.95)))
    # use direct separable rank-one projection at probe lambda
    q,w=v38.gauss_samples(1.,121)
    for r in rank_rows:
        if not r['conditional_pass']:continue
        Lx,Ly=r['Lx_um']*1e-6,r['Ly_um']*1e-6;theta=np.deg2rad(r['angle_deg'])
        sx=np.cos(theta)*np.deg2rad(.02);sy=np.deg2rad(.02)
        sepq=np.sin(theta+np.deg2rad(.5))-np.sin(theta)
        delta=np.sin(theta+np.deg2rad(r['misalignment_deg']))-np.sin(theta)
        base=rank_moments(Lx,Ly,.02,.5,r['angle_deg'],r['misalignment_deg'])
        vals=[]
        for lam in wavelengths:
            py=np.sinc(Ly*q*sy/lam)**2
            pg=np.sinc(Lx*(q*sx+delta)/lam)**2
            pb=np.sinc(Lx*(q*sx+delta+sepq)/lam)**2
            B=float((w@pb)*(w@py));G2=float((w@(pg**2))*(w@(py**2)));B2=float((w@(pb**2))*(w@(py**2)))
            G0,B0,*_=base[int(np.argmin(abs(WL-lam)))]
            scale=r['phase550']*(1 if r['achromatic'] else 550e-9/lam)/len(WL)
            t,z=amplitudes(scale*(G0+r['ratio']*B0),r['push_pull'])
            tc,_=amplitudes(scale*r['ratio']*B0,r['push_pull'])
            vals.append([abs(z)**2*G2,1+2*np.real(t-1)*B+abs(t-1)**2*B2,
                         1+2*np.real(tc-1)*B+abs(tc-1)**2*B2])
        a=np.min(vals,axis=0)
        out.append(dict(model='rank_one',geometry={k:r[k] for k in ('Lx_um','Ly_um','angle_deg','misalignment_deg','ratio','push_pull','achromatic')},
             phase550=r['phase550'],R=float(a[0]),T=float(a[1]),cold_T=float(a[2]),
             pass_dense=bool(a[0]>=.5 and min(a[1:])>=.95)))
    return out

def kerr_roots(detuning,drive):
    """One-port driven Kerr mode: y=x[1+(delta-x)^2].
    x=2*g_U*U/kappa, y=8*g_U*P/kappa^2 for ideal coupling.
    Stability eigenvalues in units kappa/2. No extra pump.
    """
    roots=np.roots([1.,-2*detuning,1+detuning**2,-drive])
    out=[]
    for root in sorted(z.real for z in roots if abs(z.imag)<1e-7 and z.real>=0):
        rad=root*root-(detuning-2*root)**2
        maxreal=-1+math.sqrt(max(0.,rad))
        out.append(dict(x=float(root),max_real_eigen=float(maxreal),
                        stable=bool(maxreal<0)))
    return out


def kerr_screen():
    rows=[]
    lam=550e-9;n=2.;V=(lam/(2*n))**3
    P=min(IRR*1e-6/2,IRR*lam**2/(4*np.pi*np.deg2rad(.02)**2))
    # ideal non-overlapping equal spectral channels; linewidth equals assigned
    # width, not flat-topped response. Tiny volume and zero intrinsic loss.
    for N,n2 in itertools.product((1,5,100,10000,1000000,100000000,10000000000),(2.4e-19,1e-16,1e-12)):
        kappa=2*np.pi*BAND/N
        g=OMEGA*n2*C/(n*n*V)
        y=8*g*(P/N)/kappa**2
        pc=(8/(3*math.sqrt(3)))*kappa**2/(8*g)
        rows.append(dict(bins=N,n2=n2,V_m3=V,power_per_bin_W=P/N,Q=OMEGA/kappa,
                         photon_lifetime_s=1/kappa,cusp_power_W=pc,drive=y,
                         cusp_deficit=pc/(P/N),cusp_budget_pass=bool(P/N>=pc),
                         roots_at_detuning_2=kerr_roots(2.,y)))
    return rows


def cascade_demo():
    """Fixed total nonlinear phase divided among N unitary stages.
    Aligned rotations saturate the angular bound; static rotations can only
    redistribute sensitivity. No gain in accumulated action from N itself.
    """
    rows=[]
    for phi,N in itertools.product((.004775,.1,MZI_GATE,math.pi/2),(1,4,16,64)):
        u=np.eye(2,dtype=complex)
        t,r=amplitudes(phi/N,True)
        U=np.array([[t,r],[r,t]])
        for _ in range(N):u=U@u
        rows.append(dict(total_phase=phi,stages=N,R=float(abs(u[1,0])**2),
                         expected_R=math.sin(phi/2)**2,
                         unitary_error=float(np.max(abs(u.conj().T@u-np.eye(2))))))
    return rows

def run(v38_data, optical_checkpoint=None):
    for r in v38_data['resources']:
        if r['phase_pass'] != (r['phase550']>=math.pi/2 and r['transmission']>=.95):
            raise ValueError("V38 phase flag inconsistent")
    for r in v38_data['mechanical']:
        if r['necessary_pass'] != (r['k_max_N_m']>=max(r['k_thermal_N_m'],r['k_timing_N_m'])):
            raise ValueError("V38 mechanics flag inconsistent")
    if optical_checkpoint is not None:
        optical_rows=optical_checkpoint["optical"];resource=optical_checkpoint["resources"]
    else:
        cache={}
        def ws(L,sig,sep,ang,off):
            key=(L,sig,sep,ang,off)
            if key not in cache:cache[key]=[v38.modal_weights(l,L*1e-6,sig,sep,ang,off) for l in WL]
            return cache[key]
        # Factorial focused search around nearest V38 case; one fixed alignment,
        # not a claim of globally optimized plant. Two polarizations equal ideal.
        optical_rows=[]
        geometries=[(L,.02,sep,0.,0.) for L in (80,100,120,160,220) for sep in (.5,1.)]
        geometries += [(100,.02,.5,ang,off) for ang,off in [(0.,.5),(60.,0.),(60.,.5),(74.5,0.),(74.5,.5)]]
        geometries += [(100,.1,.5,0.,0.)]
        for (L,sig,sep,ang,off),ratio,push,ach in itertools.product(geometries,(.001,.1),(False,True),(False,True)):
            w=ws(L,sig,sep,ang,off)
            best=optimize(w,ratio,push,ach)
            ph,_=v38.phase_budget(2.4e-19,1.,100.,(550e-9/4)**2,IRR*(L*1e-6)**2/2)
            benchmark=optical(w,ph,ratio,push,ach)
            optical_rows.append(dict(L_um=L,sigma_deg=sig,separation_deg=sep,angle_deg=ang,offset=off,ratio=ratio,
              push_pull=push,achromatic=ach,**best,conditional_pass=best['score']>=1,
              reference_phase=ph,reference_R=benchmark['R'],required_n2=2.4e-19*best['phase550']/ph))
        # Re-audit all 38 rows with actual phase, loss, same thermal-free ideal
        # router. Test both physical single-arm response and hypothetical push-pull,
        # using per-aperture V38 radiance-capped power, no second power cap.
        resource=[]
        for r in v38_data['resources']:
            if not r['phase_pass']:continue
            w=ws(r['aperture_um'],r['sigma_deg'],.5,0.,0.)
            models=[]
            for ratio,push,ach,pooled in itertools.product((.001,.1),(False,True),(False,True),(False,True)):
                actual=optical(w,r['phase550'],ratio,push,ach,pooled,r['transmission'])
                models.append(dict(ratio=ratio,push_pull=push,achromatic=ach,pooled=pooled,**actual))
            resource.append(dict(**r,models=models,exact_passes=sum(m['score']>=1 for m in models),
                reference_material=False,ratio_to_SiN=r['n2_m2_W']/2.4e-19))
    # Test a smaller fixed nonlinear overlap/length, not actual lossless gain.
    # Candidate phases from V38/V39 matching geometry; not a full tuning search.
    for row in resource:
        w=[v38.modal_weights(l,row['aperture_um']*1e-6,row['sigma_deg'],.5,0.,0.) for l in WL]
        for model in row['models']:
            ratio,push,ach,pooled=(model[k] for k in ('ratio','push_pull','achromatic','pooled'))
            phases=[r['best']['phase550'] for r in v38_data['networks'] if
                    r['aperture_um']==row['aperture_um'] and r['sigma_deg']==row['sigma_deg']
                    and r['separation_deg']==.5 and r['angle_deg']==0 and r['bin_offset']==0
                    and r['background_ratio']==ratio and r['pooled']==pooled]
            phases += [r['phase550'] for r in optical_rows if
                r['L_um']==row['aperture_um'] and r['sigma_deg']==row['sigma_deg']
                and r['separation_deg']==.5 and r['angle_deg']==0 and r['offset']==0
                and r['ratio']==ratio and r['push_pull']==push and r['achromatic']==ach and not pooled]
            best=None
            for p in phases:
                if p>row['phase550']:continue
                a=optical(w,p,ratio,push,ach,pooled,row['transmission'])
                if best is None or a['score']>best['score']:best=dict(phase550=p,**a)
            model['tuned_candidate']=best
        row['tuned_passes']=sum(m['tuned_candidate'] is not None and m['tuned_candidate']['score']>=1 for m in row['models'])
    mechanical=[];binary=[]
    for r in v38_data['mechanical']:
        if not r['necessary_pass']:continue
        A,rho,G=r['area_m2'],r['areal_mass_kg_m2'],r['force_enhancement']
        mechanical.append(dict(v38=r, cases=[leverage(A,rho,G,g,read,T,limited) for g,read,T,limited in
             itertools.product((.01,.1,1.,10.,100.),(1.,G),TEMPS,(False,True))]))
        binary.extend(two_state(A,rho,G,g,read,B,T,limited) for g,read,B,T,limited in itertools.product(
            (.1,1.,10.),(1.,G),(1.,3.,6.,10.,20.),TEMPS,(False,True)))
    # Unenhanced and shared drive/readout work benchmark. Full power assigned
    # to one coordinate; an actual sorter can only reduce it.
    shared=[dict(area=A,T_K=T,phase=math.pi,work_over_kT=IRR*A*math.pi/(OMEGA*KB*T),
                min_area_for_log19=LOG19*OMEGA*KB*T/(IRR*math.pi),
                mode_capped_work_over_kT=min(IRR*A/2,IRR*(550e-9)**2/(4*np.pi*np.deg2rad(.02)**2))*math.pi/(OMEGA*KB*T)) for A,T in itertools.product(
                    (1e-8,1e-6,1e-4,.01,1.),TEMPS)]
    critical=critical_scan()
    rank=rank_scan()
    dense=dense_validate(optical_rows,rank)
    return dict(optical=optical_rows,resources=resource,mechanical=mechanical,binary=binary,
        shared_work=shared,critical=critical,critical_steps=step_quartic(),rank_one=rank,dense_probe=dense,kerr=kerr_screen(),cascade=cascade_demo(),
        universal_checks=dict(unitary_cascade_min_generator_action=MZI_GATE,balanced_MZI_min_differential_phase_sum=2*MZI_GATE,
          same_mode_required_overlap_max=.1,bandwidth_Hz=BAND,
          binary_min_work_kT=LOG19,binary_min_work_95_to_95_kT=2*LOG19),
        summary=dict(optical_cases=len(optical_rows),optical_conditional_passes=sum(r['conditional_pass'] for r in optical_rows),
            reference_optical_passes=sum(r['reference_R']>=.5 for r in optical_rows),
            dense_probe_cases=len(dense),dense_probe_passes=sum(r["pass_dense"] for r in dense),
            resource_rows=len(resource),resource_test_cases=sum(len(r['models']) for r in resource),
            resource_rows_with_exact_pass=sum(r['exact_passes']>0 for r in resource),
            resource_rows_with_tuned_pass=sum(r["tuned_passes"]>0 for r in resource),
            mechanical_rows=len(mechanical),leverage_cases=sum(len(r['cases']) for r in mechanical),
            leverage_necessary_passes=sum(c['necessary_pass'] for r in mechanical for c in r['cases']),
            binary_cases=len(binary),binary_ideal_passes=sum(r['pass_ideal'] for r in binary),
            critical_cases=len(critical),critical_optical_passes=sum(r['cold_T']>=.95 and r['hot_R']>=.5 for r in critical),
            rank_one_cases=len(rank),rank_one_passes=sum(r["conditional_pass"] for r in rank),qualified=0))


def main():
    p=argparse.ArgumentParser();p.add_argument('--v38',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--optical-checkpoint',type=Path)
    a=p.parse_args();data=json.loads(a.v38.read_text());r=run(data,json.loads(a.optical_checkpoint.read_text()) if a.optical_checkpoint else None)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print('GS_V390',json.dumps(r['summary']))

if __name__=='__main__':main()
