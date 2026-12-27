"""V42: corrected photon momentum, finite isolated groups, thermal floor.
Diagnostic ideal relay and linear passive mechanics; not device qualification.
"""
import argparse, json, math, itertools
from pathlib import Path
import numpy as np
from v41_localized_distributed import (NOMINAL,PITCH,E_LINK,RHO_LINK,mirror,force,
    evaluate,cross_channel,coherent_metrics,covariance)
from v40_multimode_force import WL,TEMPS,C,KB,IRR,OMEGA90,moments,optical,residual

def corrected_legacy(archived):
    """Recheck all original in-artifact distributed passes, both fixed spring
    and nominal recalibration; corrected force only. No mutation of archive."""
    rows=[]
    for a in archived['distributed']:
        if not a['conditional_pass']:continue
        m=mirror(a['material'],a['kind'],a['pairs'],a['radius_um'],a['NA'])
        args=(m,NOMINAL,a['tap'],a['encounters'],a['H'],a['side'],a['link_area_m2'])
        v=evaluate(*args);f=evaluate(*args,fixed_k=a['k_N_m'])
        rows.append(dict(material=a['material'],kind=a['kind'],pairs=a['pairs'],
            radius_um=a['radius_um'],NA=a['NA'],tap=a['tap'],H=a['H'],
            encounters=a['encounters'],side=a['side'],link_area_m2=a['link_area_m2'],
            old_force=a['force_hot_N'],force=v['force_hot_N'],
            force_ratio=a['force_hot_N']/v['force_hot_N'],old_t90=a['t90_s'],
            corrected_t90=v['t90_s'],fixed_score=f['score'],retuned_score=v['score'],
            fixed_pass=f['conditional_pass'],retuned_pass=v['conditional_pass']))
    return rows

def weak_variance_limit(qcold,H,tap,loss,geom=NOMINAL):
    """Necessary thermal variance ceiling for a single pupil's exact
    Gaussian weak-mode transmission. Valid for cos(phi)>0 and cos(phi/2)>0;
    then both dependent exponential terms decrease with variance."""
    slope=4*np.pi*H/WL;mom=moments(*geom)
    if np.any(np.cos(slope*qcold)<=0):return 0.
    def T(v):return float(optical(qcold,v,slope,tap,(1-loss)**H,mom)['T_selected'].min())
    if T(0.)<.95:return 0.
    lo=0.;hi=(WL[-1]/H)**2
    if T(hi)>=.95:return math.inf
    for _ in range(42):
        mid=(lo+hi)/2
        if T(mid)>=.95:lo=mid
        else:hi=mid
    return lo

def floor_screen(m,fh,fc,H,tap,phase,loss,link_area=0):
    q=phase*700e-9/(4*np.pi*H);k=fh/q;qc=fc/k
    mass=m['mass_kg']+2*RHO_LINK*link_area*PITCH
    t90=OMEGA90*math.sqrt(mass/k)
    vlim=weak_variance_limit(qc,H,tap,loss)
    minimum_sites=None if vlim<=0 else math.ceil(KB*358.15/(k*vlim))
    q10=q+(qc-q)*residual(.01,math.sqrt(k/mass))
    exact=optical(q10,0,4*np.pi*H/WL,tap,(1-loss)**H,moments(*NOMINAL))
    return dict(k_N_m=k,q_hot_m=q,q_cold_m=qc,mass_kg=mass,t90_s=t90,
        force_hot_N=fh,force_cold_N=fc,variance_ceiling_m2=vlim if math.isfinite(vlim) else None,
        rigid_min_sites=minimum_sites,rigid_min_side=None if minimum_sites is None else math.ceil(math.sqrt(minimum_sites)),
        R10_noiseless=float(exact['R'].min()),timing_possible=bool(t90<=.01),
        weak_noiseless_possible=bool(vlim>0))

def graph(side,k,kc,kedge):
    """Two side x side groups in x; only boundary links span them.
    y direction stays uniform in deterministic excitation. Uniform masses."""
    n=2*side;kx=np.full(n-1,kc);kx[side-1]=kedge
    A=np.diag(np.r_[0.,kx]+np.r_[kx,0.])+np.diag(-kx,1)+np.diag(-kx,-1)
    # Diagonalize normalized Laplacian, not kI+large matrix:
    # avoids small common-mode eigenvalue cancellation.
    scale=max(kc,kedge,1e-300);ev,U=np.linalg.eigh(A/scale)
    ev=np.maximum(ev,0)*scale
    # Exact zero modes (one per connected component). Roundoff on zero
    # otherwise biases the thermal floor. The remaining modes are resolved
    # only when inter-group spring exceeds numerical roundoff.
    ev[0]=0.
    if kedge==0:ev[1]=0.
    y=4*kc*np.sin(np.pi*np.arange(side)/(2*side))**2
    V=np.cos(np.pi*(np.arange(side)[:,None]+.5)*np.arange(side)/side)*np.sqrt(2/side)
    V[:,0]=1/math.sqrt(side)
    eig=k+ev
    var=(U*U)@(1/(eig[:,None]+y[None,:]))@(V*V).T
    return eig,U,var

def modal_state(eig,U,k,mass,fc,fh,bright,t=None,recovery=False):
    """Exact step from cold or from illuminated equilibrium, local
    damping coefficient 2 sqrt(km). Passive modal underdamped response."""
    z=(U.T@(bright*(fh-fc)))/eig
    if t is None:fac=np.ones_like(eig)
    else:
        w0=math.sqrt(k/mass);wd=np.sqrt(np.maximum(eig-k,0)/mass)
        rem=np.exp(-w0*t)*(np.cos(wd*t)+w0*t*np.sinc(wd*t/np.pi))
        fac=rem if recovery else 1-rem
    return fc/k+U@(z*fac)

def site_optical(q,var,H,tap,loss,geom=NOMINAL):
    """Exact local Gaussian matched-power expectation, not a claim that
    separate pupils preserve far-field coherent phase across the window."""
    G,B,G2,B2=moments(*geom);s=4*np.pi*H/WL
    phase=q[:,None,None]*s;v=var[:,:,None]*s*s
    a=(1-tap)*(1-loss)**H
    t=np.sqrt(a)*np.cos(phase/2)*np.exp(-v/8)
    t2=a*(1+np.cos(phase)*np.exp(-v/2))/2
    def T(M,M2):return 1+2*(t-1)*M+(1-2*t+t2)*M2
    return (a-t2)*G2,T(B,B2),T(G,G2)

def group_trial(side,base,link_area,edge_ratio,pattern,H,tap,loss):
    k=base['k_N_m'];mass=base['mass_kg']+2*RHO_LINK*link_area*PITCH
    kc=E_LINK*link_area/PITCH if side>1 else 0.
    # Each of side links along boundary; edge ratio is per boundary node.
    ke=edge_ratio*k
    # Additional boundary-link mass (conservative uniform ballast).
    mass+=RHO_LINK*(ke*PITCH/E_LINK)*PITCH
    eig,U,v=graph(side,k,kc,ke)
    bright=np.arange(2*side)<(side if pattern=='aligned' else max(1,side//2))
    fc=base['force_cold_N'];fh=base['force_hot_N']
    hot=modal_state(eig,U,k,mass,fc,fh,bright)
    rise=modal_state(eig,U,k,mass,fc,fh,bright,.01)
    rec=modal_state(eig,U,k,mass,fc,fh,bright,.1,True)
    q0=np.full(2*side,fc/k)
    rows=[]
    for T in TEMPS:
        var=v*KB*T
        R,Th,Tw=site_optical(hot,var,H,tap,loss)
        R10,_,_=site_optical(rise,var,H,tap,loss)
        _,_,Tc=site_optical(q0,var,H,tap,loss)
        _,_,Tr=site_optical(rec,var,H,tap,loss)
        # Sample the full rise and recovery for useful background, including
        # possible internal-mode ringing. Not a continuous-time proof.
        bg=min(float(Th.min()),*(float(site_optical(modal_state(eig,U,k,mass,fc,fh,bright,t),var,H,tap,loss)[1].min()) for t in np.linspace(0,.01,9)),
            *(float(site_optical(modal_state(eig,U,k,mass,fc,fh,bright,t,True),var,H,tap,loss)[1].min()) for t in np.linspace(0,.1,9)))
        metrics=dict(R=float(R[bright].min()),R10=float(R10[bright].min()),
             T_background=bg,T_dark=float(Tw[~bright].min()),T_weak=float(Tc.min()),
             T_recovery=float(Tr.min()))
        score=min(metrics['R']/.5,metrics['R10']/.5,*(metrics[x]/.95 for x in ('T_background','T_dark','T_weak','T_recovery')),
                  .01/(OMEGA90*math.sqrt(mass/k)))
        rows.append(dict(temperature_K=float(T),**metrics,score=score))
    return dict(side=side,sites=side**2,pattern=pattern,edge_ratio=edge_ratio,
        link_area_m2=link_area,mass_kg=mass,kc_over_k=kc/k,
        edge_area_m2=ke*PITCH/E_LINK,thermal_rms_max_m=math.sqrt(float(v.max())*KB*358.15),
        t90_s=OMEGA90*math.sqrt(mass/k),hot_bright_min=float(hot[bright].min()/base['q_hot_m']),
        hot_dark_max=float(hot[~bright].max()/base['q_hot_m']),
        score=min(r['score'] for r in rows),conditional_pass=all(r['score']>=1 for r in rows),temperatures=rows)

def flexural_isolation(base):
    """Ideal clamped-guided slender beam; residual axial tension adds the
    leading geometric stiffness scale sigma*A/L. Not an exact preloaded
    beam solution, but a sensitivity screen with charged physical mass."""
    rows=[]
    for L,w,t,sigma in itertools.product((30e-6,PITCH,160e-6),(50e-9,100e-9,500e-9),
                                          (20e-9,50e-9,100e-9),(0.,1e3,1e6)):
        kb=E_LINK*w*t**3/L**3;kt=sigma*w*t/L
        mass=RHO_LINK*w*t*L
        x=(kb+kt)/base['k_N_m']
        opt=cross_channel(x,base['force_cold_N']/base['force_hot_N'],
                          base['phase'],base['H'],base['tap'],1e-4)
        rows.append(dict(length_m=L,width_m=w,thickness_m=t,stress_Pa=sigma,
            bending_N_m=kb,tension_scale_N_m=kt,mass_kg=mass,**opt,
            t90_s=OMEGA90*math.sqrt((base['mass_kg']+mass)/base['k_N_m']),
            isolated_noiseless=bool(opt['weak_T_min']>=.95 and opt['R_min']>=.5)))
    return rows

def run(corrected, archived=None):
    # Screen all material mirrors using a finite phase/readout/tap grid.
    # First cheap timing test, then exact necessary weak noise floor.
    floors=[]
    for a in corrected['mirrors']:
        m=mirror(a['material'],a['kind'],a['pairs'],a['radius_um'],a['NA'])
        for tap,enc in itertools.product((.005,.012,.02,.03),(100,10000)):
            fh,fc,ge=force(m,NOMINAL,tap,enc,1e-4)
            for H,phase in itertools.product((1,10,30,100),(1.65,1.8,1.95)):
                q=phase*700e-9/(4*np.pi*H);k=fh/q
                if OMEGA90*math.sqrt(m['mass_kg']/k)>.01:continue
                b=floor_screen(m,fh,fc,H,tap,phase,1e-4)
                floors.append(dict(**{key:a[key] for key in ('material','kind','pairs','radius_um','NA')},
                    tap=tap,encounters=enc,H=H,phase=phase,effective_encounters=ge,**b))
    weak_possible=[r for r in floors if r['rigid_min_sites'] is not None]
    viable=[r for r in weak_possible if r['R10_noiseless']>=.5]
    ranked=sorted(viable,key=lambda r:r['rigid_min_sites'])
    # Select diverse configurations by distinct material, H and encounter count;
    # top six floor cases plus the best each H, no claim of exhaustive finite-grid search.
    choice=ranked[:6]
    for H in (1,10,30,100):
        a=next((r for r in ranked if r['H']==H),None)
        if a is not None and a not in choice:choice.append(a)
    groups=[]
    # Full exact graph is restricted to 32x32 groups, resolved static
    # edge stiffness; beyond it the rigorous zero-mode floor gives a screen.
    for index,b in enumerate(choice):
        for side,area,e,pat in itertools.product((2,8,16,32),(1e-18,1e-16),(0.,.01,.1),('aligned','straddled')):
            v=group_trial(side,b,area,e,pat,b['H'],b['tap'],1e-4)
            groups.append(dict(candidate=index,**v))
    legacy=corrected_legacy(archived) if archived is not None else []
    flexure=flexural_isolation(choice[0]) if choice else []
    return dict(corrected_v41=corrected['summary'],legacy_pass_reaudit=legacy,
        timing_survivors=floors,selected=choice,group_trials=groups,flexural_isolation=flexure,
        summary=dict(screened=len(corrected['mirrors'])*2*4*4*3,timing_survivors=len(floors),
            weak_necessary_survivors=len(weak_possible),noiseless_rise_screen_survivors=len(viable),
            min_rigid_sites=min((r['rigid_min_sites'] for r in weak_possible),default=None),
            min_rigid_sites_noiseless_rise=min((r['rigid_min_sites'] for r in viable),default=None),
            flexure_cases=len(flexure),flexure_noiseless_isolation=sum(r['isolated_noiseless'] for r in flexure),
            candidates=len(choice),group_trials=len(groups),group_aligned_pass=sum(r['conditional_pass'] and r['pattern']=='aligned' for r in groups),
            group_straddled_pass=sum(r['conditional_pass'] and r['pattern']=='straddled' for r in groups),
            archive_checked=len(legacy),archive_fixed_pass=sum(r['fixed_pass'] for r in legacy),
            archive_retuned_pass=sum(r['retuned_pass'] for r in legacy),qualified=0))

def main():
    p=argparse.ArgumentParser();p.add_argument('--v41',required=True,type=Path);p.add_argument('--archived-v41',type=Path);p.add_argument('--output',required=True,type=Path)
    a=p.parse_args();r=run(json.loads(a.v41.read_text()),json.loads(a.archived_v41.read_text()) if a.archived_v41 else None)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(r,indent=2,allow_nan=False,default=lambda x:x.item())+'\n')
    print('GS_V420',json.dumps(r['summary']))

if __name__=='__main__':main()
