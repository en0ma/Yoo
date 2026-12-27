"""V40: passive angular sorter, tapped drive and collective mechanical readout.
Diagnostic upper envelope; no physical implementation or automotive qualification.
"""
import argparse
import itertools
import json
import math
from pathlib import Path
from functools import lru_cache
import numpy as np
from v38_modal_architecture import C,KB,IRR,OMEGA90,gauss_samples

WL=np.linspace(400e-9,700e-9,31)
TEMPS=np.array([253.15,298.15,358.15])
HPLANCK=6.62607015e-34

@lru_cache(maxsize=256)
def moments(lx,ly,sigma,sep,angle,offset=0.):
    """One selected angular mode per tile, separable rectangular pupil.
    Gaussian angular mixture; no adaptive steering or source labels."""
    q,w=gauss_samples(1.,121)
    t=math.radians(angle)
    sx=math.cos(t)*math.radians(sigma);sy=math.radians(sigma)
    sepq=math.sin(t+math.radians(sep))-math.sin(t)
    off=math.sin(t+math.radians(offset))-math.sin(t)
    G=[];B=[];G2=[];B2=[]
    for lam in WL:
        py=np.sinc(ly*q*sy/lam)**2
        pg=np.sinc(lx*(q*sx+off)/lam)**2
        pb=np.sinc(lx*(q*sx+off+sepq)/lam)**2
        G.append((w@pg)*(w@py));B.append((w@pb)*(w@py))
        G2.append((w@(pg**2))*(w@(py**2)));B2.append((w@(pb**2))*(w@(py**2)))
    return np.array([G,B,G2,B2])

def effective_passes(n,loss):
    """Sequential encounters with a moving mirror; each encounter loses
    a fraction of drive power to other ports. No resonant buildup implied."""
    if not isinstance(n,int) or n<1 or not 0<=loss<1:raise ValueError("invalid encounters")
    return n if loss==0 else -math.expm1(n*math.log1p(-loss))/loss

def residual(t,omega):
    z=t*omega
    return (1+z)*math.exp(-z)

def optical(mean,variance,slope,tap,through,mom):
    """Gaussian thermal position; amplitudes t=sqrt((1-tap)*through)cos(phi/2),
    r=-i sqrt((1-tap)*through)sin(phi/2); untapped complement is identity.
    Selected-mode discarded fraction goes to explicit auxiliary ports.
    Mean and variance are coordinate, not phase. Output matched power."""
    G,B,G2,B2=mom
    phi=slope*mean;v=slope*slope*variance
    a=(1-tap)*through
    mean_t=np.sqrt(a)*np.cos(phi/2)*np.exp(-v/8)
    mean_t2=a*(1+np.cos(phi)*np.exp(-v/2))/2
    mean_r2=a-mean_t2
    def trans(M,M2):return 1+2*(mean_t-1)*M+(1-2*mean_t+mean_t2)*M2
    return dict(R=mean_r2*G2,T=trans(B,B2),T_selected=trans(G,G2),
                total_R=mean_r2*G,total_T=1-G+mean_t2*G,aux=(1-a)*G)

def minimum_transmission(qlo,qhi,var,slope,tap,through,M,M2):
    """Exact minimum for monotonic phase interval within [0,2pi] in phi.
    T(c)=A c²+B c+C where c=cos(phi/2). Include interior vertex."""
    if qlo<0 or np.any(qhi*slope/2>np.pi):raise ValueError("phase interval outside first readout lobe")
    a=(1-tap)*through;v=slope*slope*var
    A=a*M2*np.exp(-v/2)
    B=2*(M-M2)*math.sqrt(a)*np.exp(-v/8)
    D=1-2*M+M2+a*M2*(1-np.exp(-v/2))/2
    lo=np.cos(qhi*slope/2);hi=np.cos(qlo*slope/2)
    vertex=np.divide(-B,2*A,out=lo.copy(),where=A>0)
    c=np.clip(vertex,lo,hi)
    return A*c*c+B*c+D

def membrane_reflectance(thickness,n=2.):
    """Ideal symmetric air/dielectric/air slab at normal incidence."""
    R=((n-1)/(n+1))**2
    z=np.sin(2*np.pi*n*thickness/WL)**2
    return 4*R*z/((1-R)**2+4*R*z)

def case(geom,N,rho,G,H,tap,loss,phase700=2.285,ratio=.1,film_nm=None,fixed_k=None):
    """One fixed mechanical collective coordinate, N disjoint pupils.
    Drive tap reflects in a separate port (not counted toward desired R).
    Weak glare 0.1 of bright plus same background. Fixed preload zero.
    Full-area optical power of rank-selected projection, not N modes in one
    diffraction port. Ideal transverse relay and same-sign force encounters.
    Readout is a balanced phase differential with no net mean drive granted.
    """
    lx,ly,sigma,sep,angle,offset=geom
    mom=moments(lx,ly,sigma,sep,angle,offset)
    g,b,_,_=mom
    A=N*lx*ly;mass=rho*A
    P=IRR*A*math.cos(math.radians(angle))
    Pg=P*float(g.mean());Pb=ratio*P*float(b.mean())
    pc=tap*(.1*Pg+Pb);ph=tap*(Pg+Pb)
    ge=effective_passes(G,loss)
    if film_nm is None:
        Fhot=2*ph*ge/C;Fcold=2*pc*ge/C
    else:
        # Transmitted light leaves the drive loop. The force is 2R P/c
        # per encounter, with return factor R*(1-loss). Spectral average.
        refl=membrane_reflectance(film_nm*1e-9)
        ret=refl*(1-loss)
        gain=refl*(-np.expm1(G*np.log(np.maximum(ret,1e-300))))/(1-ret)
        Fhot=2*tap*P*float(np.mean((g+ratio*b)*gain))/C
        Fcold=2*tap*P*float(np.mean((.1*g+ratio*b)*gain))/C
        ge=float(np.mean(gain))
    slope=4*np.pi*H/WL
    qhot=phase700*700e-9/(4*np.pi*H)
    k=Fhot/qhot if fixed_k is None else fixed_k
    qhot=Fhot/k
    omega=math.sqrt(k/mass);damping=2*mass*omega
    cold=Fcold/k
    hot10=qhot+(cold-qhot)*residual(.01,omega)
    cold100=cold+(qhot-cold)*residual(.1,omega)
    through=math.exp(H*math.log1p(-loss))
    # Shot noise estimate: fully correlated sequential impulses per tapped
    # photon, Poisson arrivals, no excess thermal bunching; not used in pass
    # because actual source noise spectrum and readout force omitted.
    Sshot=8*HPLANCK*C/550e-9*ph*ge**2/C**2
    shot_equiv_K=Sshot/(4*damping*KB)
    rows=[]
    for T in TEMPS:
        var=KB*T/k
        coldout=optical(cold,var,slope,tap,through,mom)
        h=optical(qhot,var,slope,tap,through,mom)
        h10=optical(hot10,var,slope,tap,through,mom)
        rec=optical(cold100,var,slope,tap,through,mom)
        # Check both weak selected direction and useful background;
        # no credit to auxiliary beam. Hot useful T over full rise
        # between cold/hot: sample 17 positions, steady hot included.
        # For chosen phase700<pi, shortest wavelength may exceed pi;
        # analytic minimum mean cos over interval at phi/2<=pi.
        # T is monotonic in cos for noiseless; derivative with noise also
        # nonnegative for 0<=B2<=B, so worst at maximal q in this range.
        metrics=dict(R=float(h['R'].min()),R10=float(h10['R'].min()),
            T_hot=float(minimum_transmission(cold,qhot,var,slope,tap,through,b,mom[3]).min()),T_cold=float(coldout['T'].min()),
            T_weak_selected=float(coldout['T_selected'].min()),
            T_recovery=float(min(rec['T_selected'].min(),rec['T'].min())),
            closure=float(np.max(abs(h['total_R']+h['total_T']+h['aux']-1))))
        score=min(metrics['R']/.5,metrics['R10']/.5,metrics['T_hot']/.95,
                  metrics['T_cold']/.95,metrics['T_weak_selected']/.95,
                  metrics['T_recovery']/.95,.01/(OMEGA90/omega))
        rows.append(dict(T_K=float(T),**metrics,score=score,pass_conditional=bool(score>=1)))
    return dict(lx_um=lx*1e6,ly_um=ly*1e6,sigma_deg=sigma,separation_deg=sep,angle_deg=angle,
        offset_deg=offset,film_nm=film_nm,N=N,area_m2=A,areal_mass=rho,drive_encounters=G,effective_encounters=ge,
        readout_encounters=H,tap=tap,loss_per_encounter=loss,phase700=phase700,ratio=ratio,
        selected_glare_power_W=Pg,drive_power_hot_W=ph,force_hot_N=Fhot,mass_kg=mass,
        stiffness_N_m=k,omega_rad_s=omega,t90_s=OMEGA90/omega,thermal_rms_358_m=math.sqrt(KB*358.15/k),
        readout_displacement_m=qhot,drive_work_kT=Fhot*qhot/(KB*358.15),
        readout_through=through,shot_equiv_K=shot_equiv_K,
        drive_path_m=G*.002,readout_path_m=H*.002,
        score=min(r['score'] for r in rows),all_T_pass=all(r['pass_conditional'] for r in rows),temperatures=rows)

def audit_prior(v39):
    """Independent classification count; quantify lossless tap-only penalty
    at fixed displacement: k -> f k, kinetic time -> t/sqrt(f).
    This is a necessary adjustment, not a re-run of nonlinear buckling."""
    full=[c for r in v39['mechanical'] for c in r['cases'] if c['necessary_pass']]
    binary=[r for r in v39['binary'] if r['pass_ideal']]
    return dict(v39_summary=v39['summary'],leverage_pass_count=len(full),binary_pass_count=len(binary),
        tap_timing_diagnostic=[dict(tap=f,leverage_timing_possible=sum(c['t90']/math.sqrt(f)<=.01 for c in full),
             binary_work_above_ln19=sum(c['work_kT']*f>=math.log(19) for c in binary)) for f in (.01,.03,.05)])

def run(v39):
    # Focus on spatially separated cases and one exact-overlap control. All
    # settings fixed at each case; no collective averaging across angles.
    geoms=[(lx*1e-6,ly*1e-6,.02,sep,ang,off) for lx,ly,sep,ang,off in
        ((100,30,.5,0,0),(160,30,.5,0,0),(160,30,.5,60,0),(160,30,.5,74.5,0),
         (160,30,.5,0,.02),(160,30,0,0,0),(160,30,.1,0,0),(160,30,1,0,0))]
    rows=[]
    for geom,N,rho,G,H,tap,loss in itertools.product(geoms,(1,100,10000,1000000),
            (1e-6,1e-4,3.1e-4),(1,100,10000),(1,100,10000),(.003,.01,.03),(0.,1e-4)):
        rows.append(case(geom,N,rho,G,H,tap,loss))
    passes=[r for r in rows if r['all_T_pass']]
    film=[]
    for geom,N,th,G,H,tap in itertools.product(geoms[:5],(10000,1000000),(20.,50.,100.,200.),
                                              (1,10000),(1,100,10000),(.01,.03)):
        film.append(case(geom,N,3100*th*1e-9,G,H,tap,1e-4,film_nm=th))
    # Scalar mode-count estimate per polarization for a square direction
    # disk through each aperture; discrete mode count, not actuator count.
    mode_bank=[dict(lx_um=Lx,ly_um=Ly,wavelength_nm=lam,
               modes_per_pol=Lx*Ly/(lam*1e-3)**2*np.pi*np.sin(np.deg2rad(75))**2)
               for Lx,Ly,lam in itertools.product((100,160),(30,), (400,550,700))]
    # Near-miss refinement, then hold k fixed across different incident
    # directions/ratios. Only first lobe valid; no temperature or angle retuning.
    refined=[]
    nominal=(160e-6,30e-6,.02,.5,0.,0.)
    for tap,loss,phase in itertools.product((.008,.01,.012,.015,.018,.02,.025),
                                            (0.,1e-5,3e-5,1e-4), (1.8,2.,2.2,2.285,2.4)):
        refined.append(case(nominal,1000000,1e-6,10000,1,tap,loss,phase))
    robust=[]
    for loss in (0.,1e-5,3e-5,1e-4):
        ref=max((r for r in refined if r['loss_per_encounter']==loss),key=lambda r:r['score'])
        trials=[]
        for ang,off,ratio in itertools.product((0.,60.,74.5),(0.,.02),(.001,.1)):
            geom=(160e-6,30e-6,.02,.5,ang,off)
            trials.append(case(geom,1000000,1e-6,10000,1,ref['tap'],loss,ref['phase700'],ratio,
                               fixed_k=ref['stiffness_N_m']))
        robust.append(dict(loss=loss,reference=ref,trials=trials,all_pass=all(r['all_T_pass'] for r in trials)))
    # The full-area tap force is proportional to N, but so is moving mass.
    # No claim of actual mirror mass or independent path footprint.
    return dict(prior=audit_prior(v39),rows=rows,film=film,mode_bank=mode_bank,refined=refined,robust=robust,summary=dict(cases=len(rows),all_T_conditional=len(passes),
      unenhanced_pass=sum(r['drive_encounters']==1 and r['readout_encounters']==1 for r in passes),
      drive_single_pass=sum(r['drive_encounters']==1 for r in passes),
      readout_single_pass=sum(r['readout_encounters']==1 for r in passes),
      nonzero_loss_pass=sum(r['loss_per_encounter']>0 for r in passes),
      same_mode_pass=sum(r['separation_deg']==0 for r in passes),
      angle_74_5_pass=sum(r['angle_deg']==74.5 for r in passes),
      refined_cases=len(refined),refined_passes=sum(r["all_T_pass"] for r in refined),refined_loss_passes=sum(r["all_T_pass"] and r["loss_per_encounter"]>0 for r in refined),robust_designs=len(robust),robust_all_pass=sum(r["all_pass"] for r in robust),film_cases=len(film),film_passes=sum(r["all_T_pass"] for r in film),qualified=0))

def main():
    p=argparse.ArgumentParser();p.add_argument('--v39',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();result=run(json.loads(a.v39.read_text()))
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('GS_V400',json.dumps(result['summary']))

if __name__=='__main__':main()
