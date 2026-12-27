"""V41: localized broadband moving reflectors and distributed elastic modes.

Passive, reciprocal upper-envelope diagnostic, not a fabricated optical system.
"""
import argparse
import itertools
import json
import math
from pathlib import Path
from functools import lru_cache
import numpy as np
from v40_multimode_force import WL, TEMPS, C, KB, IRR, OMEGA90, moments, residual, optical, minimum_transmission

NOMINAL=(160e-6,30e-6,.02,.5,0.,0.)
PITCH=math.sqrt(NOMINAL[0]*NOMINAL[1])
E_LINK=150e9
RHO_LINK=3100.
MATERIALS={'tantala':(2.16,8730.),'titania':(2.40,4260.)}
LOW=(1.46,2200.)
DENSE_WL=np.linspace(400e-9,700e-9,301)

def layers(material,kind,n):
    """Air-surrounded quarter-wave, segmented, or chirped stack."""
    high=MATERIALS[material]
    if kind=='quarter': centers=np.full(n,550e-9)
    elif kind=='segmented': centers=np.repeat([450e-9,550e-9,650e-9],n//3)
    elif kind=='chirped': centers=np.linspace(410e-9,690e-9,n)
    else: raise ValueError(kind)
    return [(idx,lam/(4*idx),rho) for lam in centers for idx,rho in (high,LOW)]

def silver_index(wl):
    # Sparse interpolation of room-temperature measured data (SVC table 2).
    nm=np.array([397.3,471.3,548.5,616.7,704.3])
    return np.interp(wl*1e9,nm,[.075,.063,.065,.069,.081])-1j*np.interp(wl*1e9,nm,[2.077,2.876,3.593,4.159,4.845])

def stack_rt(ls,wl,angle=0.,pol='TE'):
    """Lossless stratified stack, conserved tangential k, air both sides.
    Forward characteristic matrix, flux-normalized reflection/transmission.
    """
    wl=np.asarray(wl); s=np.sin(angle); c0=np.cos(angle)
    y0=c0 if pol=='TE' else 1/c0
    a=np.ones_like(wl,dtype=complex);d=a.copy();b=np.zeros_like(a);c=b.copy()
    for n,t,_ in ls:
        if isinstance(n,str) and n=='silver': n=silver_index(wl)
        ct=np.sqrt(1-(s/n)**2); y=n*ct if pol=='TE' else n/ct
        delta=2*np.pi*n*t*ct/wl
        u=np.cos(delta);v=1j*np.sin(delta)
        a,b,c,d=a*u+b*v*y,a*v/y+b*u,c*u+d*v*y,c*v/y+d*u
    den=y0*a+y0*y0*b+c+y0*d
    r=(y0*a+y0*y0*b-c-y0*d)/den
    t=2*y0/den
    return abs(r)**2,abs(t)**2

def encounter_gain(r,n,loss):
    """Expected sum of reflected encounters; lost/transmitted drive exits.
    r includes clipping; no power replenishment or resonant buildup.
    """
    r=np.asarray(r)
    ret=np.clip(r*(1-loss),0,1)
    gain=np.ones_like(ret)*n
    mid=(ret>0)&(ret<1)
    gain[mid]=-np.expm1(n*np.log(ret[mid]))/(1-ret[mid])
    gain[ret==0]=1
    return r*gain

@lru_cache(maxsize=256)
def mirror(material,kind,n,radius_um,na,ideal=False,extinction=0.):
    ls=([('silver',n*1e-9,10490.)] if material=='silver' else layers(material,kind,n)) if not ideal else []
    if extinction and material!='silver' and not ideal:
        ls=[(idx-1j*extinction,t,rho) for idx,t,rho in ls]
    radius=radius_um*1e-6
    areal=sum(t*rho for _,t,rho in ls) if not ideal else 3100*20e-9
    thickness=sum(t for _,t,_ in ls) if not ideal else 20e-9
    # Scalar Gaussian focal spot, optimistic ideal relay. Finite-angle
    # mixture of plane-wave multilayer reflectances; not full-vector finite disk.
    w=WL/(np.pi*na)
    clip=-np.expm1(-2*(radius/w)**2)
    # Gaussian angular distribution truncated at nominal NA, equal azimuth
    # and polarizations; quadrature of u=sin(theta)/NA.
    u,weight=np.polynomial.legendre.leggauss(8);u=(u+1)/2
    weight=weight*u*np.exp(-2*u*u);weight/=weight.sum()
    Rs=[];As=[];Ws=[];Cs=[];closure=0.;dense_min=1.
    for theta,wt in zip(np.arcsin(na*u),weight):
        for pol in ('TE','TM'):
            if ideal: R=np.ones_like(WL); T=1-R; dense=np.ones_like(DENSE_WL)
            else:
                R,T=stack_rt(ls,WL,theta,pol)
                dense,_=stack_rt(ls,DENSE_WL,theta,pol)
            A=1-R-T
            closure=max(closure,float(np.max(np.maximum(-A,0))),float(np.max(abs(A))) if material!='silver' and not extinction else 0.)
            dense_min=min(dense_min,float(dense.min()))
            Rs.append(R*clip);As.append(np.maximum(A,0)*clip);Ws.append(wt/2);Cs.append(float(np.cos(theta)))
    return dict(mass_kg=math.pi*radius**2*areal,thickness_m=thickness,
        areal_mass_kg_m2=areal,clip_min=float(clip.min()),R_min_dense=dense_min,
        mean_R_capture=float(np.asarray(Ws)@np.asarray(Rs).mean(axis=1)),
        closure=closure,R=np.array(Rs),A=np.array(As),cos=np.array(Cs),weights=np.array(Ws),
        mean_A_capture=float(np.asarray(Ws)@np.asarray(As).mean(axis=1)),
        aspect_diameter_over_thickness=2*radius/thickness)

def force(m,geom,tap,n,loss,ratio=.1,weak=.1):
    g,b,_,_=moments(*geom)
    # Keep pupil overlap distinct from reflected encounter gain.
    # One optical momentum transfer per encounter, never gain squared.
    r=m['R']; encounters=encounter_gain(r,n,loss)
    visits=np.divide(encounters,r,out=np.ones_like(r),where=r>0)
    gain=m['weights']@((encounters+.5*m['A']*visits)*m['cos'][:,None])
    P=IRR*geom[0]*geom[1]*math.cos(math.radians(geom[4]))
    return (2*tap*P/C*float(np.mean((g+ratio*b)*gain)),
            2*tap*P/C*float(np.mean((weak*g+ratio*b)*gain)),float(gain.mean()))

def covariance(side,k,kc,T):
    """Exact trace and conservative per-site variance bound for free 2D grid.
    Cosine eigenvectors squared <= 1/n (zero mode) or 2/n. Bound also <= kBT/k.
    """
    j=np.arange(side);lam=4*np.sin(np.pi*j/(2*side))**2
    inv=1/(k+kc*(lam[:,None]+lam[None,:]))
    w=np.where(j==0,1.,2.)
    varmean=KB*T*float(inv.mean())
    vmax=min(KB*T/k,KB*T*float(w@inv@w)/side**2)
    # Exact corner variance, lower bound on maximum variance.
    wc=np.where(j==0,1.,2*np.cos(np.pi*j/(2*side))**2)
    corner=KB*T*float(wc@inv@wc)/side**2
    return varmean,vmax,corner

def coherent_metrics(geom,qhot,qcold,q10,qrec,var,H,tap,loss):
    """Conservative coherent matched-power lower bound by Jensen.
    For all nodes variance <= var and equal deterministic mean coordinate,
    real transmission mean >= sqrt(a) cos(phi/2)*exp(-varphi/8) if cos>=0;
    for negative cos use undamped cosine. Reflection has same sign first lobe.
    T lower bound valid for p in [0,1] even if amplitude changes sign:
    take minimum of (1-p+p*t)^2 over allowed t using moments, not per-p min
    except where t>=0. Here restrict to first positive-transmission half-lobe.
    """
    g,b,g2,b2=moments(*geom)
    slope=4*np.pi*H/WL
    a=(1-tap)*(1-loss)**H
    d=np.exp(-slope*slope*var/8)
    def refl(q):
        return float(np.min(a*np.sin(slope*q/2)**2*d*d*g2))
    def trans(q,M,M2):
        c=np.cos(slope*q/2)
        # If c<0, t can range from sqrt(a)*c to sqrt(a)*c*d.
        # A lower bound using each pupil projection pointwise:
        # E max(0,1-p+p*t_lower)^2 >= max(0, E[1-p+p*t_lower])^2.
        # For positive amplitude we can retain exact overlap moments.
        t=np.sqrt(a)*np.where(c>=0,c*d,c)
        exact=1+2*(t-1)*M+(t-1)**2*M2
        bound=np.maximum(0,1+(t-1)*M)**2
        return float(np.min(np.where(t>=0,exact,bound)))
    if min(qcold,qhot,q10,qrec)<0 or max(qhot,qcold,q10,qrec)*max(slope)>np.pi*2:
        raise ValueError('outside first reflection lobe')
    # Hot and cold interval: lower bound decreases with q up to 2pi.
    return dict(R=refl(qhot),R10=refl(q10),T_hot=trans(qhot,b,b2),
        T_cold=trans(qcold,b,b2),T_weak=trans(qcold,g,g2),
        T_recovery=min(trans(qrec,g,g2),trans(qrec,b,b2)))

def evaluate(m,geom,tap,enc,H,side,area_link,phase=1.8,loss=1e-4,
             fixed_k=None,ratio=.1):
    fh,fc,ge=force(m,geom,tap,enc,loss,ratio)
    q=phase*700e-9/(4*np.pi*H)
    k=fh/q if fixed_k is None else fixed_k
    q=fh/k;qc=fc/k
    # Two links/site in square grid. Uniform lumped mass even at edges
    # (edge ballast); springs are ideal axial links in displacement coordinate.
    kc=E_LINK*area_link/PITCH if side>1 else 0.
    ml=2*RHO_LINK*area_link*PITCH if side>1 else 0.
    mass=m['mass_kg']+ml
    omega=math.sqrt(k/mass); t90=OMEGA90/omega
    q10=q+(qc-q)*residual(.01,omega); qrec=qc+(q-qc)*residual(.1,omega)
    tt=[]
    for T in TEMPS:
        mean,var,corner=covariance(side,k,kc,T)
        mets=coherent_metrics(geom,q,qc,q10,qrec,var,H,tap,loss)
        score=min(mets['R']/.5,mets['R10']/.5,mets['T_hot']/.95,
                  mets['T_cold']/.95,mets['T_weak']/.95,mets['T_recovery']/.95,.01/t90)
        exact_local_score=None
        if side==1:
            mom=moments(*geom);g,b,g2,b2=mom;slope=4*np.pi*H/WL;through=(1-loss)**H
            hot=optical(q,var,slope,tap,through,mom)
            rise=optical(q10,var,slope,tap,through,mom)
            cold=optical(qc,var,slope,tap,through,mom)
            rec=optical(qrec,var,slope,tap,through,mom)
            exact_local_score=float(min(hot['R'].min()/.5,rise['R'].min()/.5,
                    minimum_transmission(qc,q,var,slope,tap,through,b,b2).min()/.95,
                    cold['T'].min()/.95,cold['T_selected'].min()/.95,
                    rec['T'].min()/.95,rec['T_selected'].min()/.95,.01/t90))
        tt.append(dict(temperature_K=float(T),variance_mean_m2=mean,variance_bound_m2=var,
                       variance_corner_m2=corner,**mets,score=score,exact_local_score=exact_local_score))
    return dict(side=side,sites=side**2,link_area_m2=area_link,link_mass_kg=ml,
        mass_kg=mass,force_hot_N=fh,force_cold_N=fc,effective_encounters=ge,
        k_N_m=k,kc_N_m=kc,t90_s=t90,q_hot_m=q,q_cold_m=qc,
        mass_ceiling_timing_kg=k/(OMEGA90/.01)**2,
        work_site_kT=fh*q/(KB*358.15),work_group_kT=side**2*fh*q/(KB*358.15),
        elastic_speed_m_s=PITCH*math.sqrt(kc/mass),temperatures=tt,
        score=min(t['score'] for t in tt),conditional_pass=all(t['score']>=1 for t in tt))

def nonuniform(side,k,kc,mass,force_hot,force_cold):
    """Exact free lattice modal step with local critical damping for uniform
    mode. Half-array illumination; undriven half has cold drive only.
    """
    j=np.arange(side);x=np.arange(side)+.5
    U=np.sqrt(2/side)*np.cos(np.pi*x[:,None]*j/side);U[:,0]=1/math.sqrt(side)
    lam=4*np.sin(np.pi*j/(2*side))**2
    # For half-plane illumination the y-uniform subspace is exact.
    eig=k+kc*lam
    f=np.full(side,force_cold);f[:side//2]=force_hot
    z=(U.T@(f-force_cold))/eig
    omega=math.sqrt(k/mass);wd=np.sqrt(np.maximum(eig-k,0)/mass)
    def state(t):
        if t is None: factor=np.ones_like(wd)
        else: factor=1-np.exp(-omega*t)*(np.cos(wd*t)+omega*t*np.sinc(wd*t/np.pi))
        return force_cold/k+U@(z*factor)
    qh=force_hot/k
    out={}
    for name,t in [('steady',None),('10ms',.01),('100ms',.1)]:
        q=state(t)/qh
        out[name]=dict(bright_min=float(q[:side//2].min()),bright_mean=float(q[:side//2].mean()),
                       dark_max=float(q[side//2:].max()),dark_mean=float(q[side//2:].mean()),
                       min=float(q.min()),max=float(q.max()))
    return out

def cross_channel(kc_over_k, cold_fraction, phase, H,tap,loss):
    """Two local angular coordinates coupled by a parasitic spring.
    Fixed forces; one bright one weak. Cross-angular transfer is not ignored.
    Returns noiseless matched-port weak T (optimistic)."""
    x=kc_over_k
    q1=(1+x+x*cold_fraction)/(1+2*x)
    q2=(x+(1+x)*cold_fraction)/(1+2*x)
    a=(1-tap)*(1-loss)**H
    return dict(kcross_over_k=x,bright_fraction=q1,weak_fraction=q2,
        R_min=float(np.min(a*np.sin(phase*700e-9/WL*q1/2)**2)),
        weak_T_min=float(np.min(a*np.cos(phase*700e-9/WL*q2/2)**2)))

def run(prior):
    rows=[]; mirrors=[]; distributed=[]
    # Localized optical drive stack (support mass omitted, optimistic).
    designs=list(itertools.product(MATERIALS,('quarter','segmented','chirped'),(6,12,24,48)))
    designs += [('silver','film',n) for n in (25,50,100,200)]
    for (material,kind,n),r,na in itertools.product(designs,(.3,.6,1.2,4.,8.),(.25,.5)):
        m=mirror(material,kind,n,r,na)
        id=dict(material=material,kind=kind,pairs=n,radius_um=r,NA=na)
        mirrors.append(dict(**id,**{k:v for k,v in m.items() if k not in ('R','A','cos','weights')}))
        for tap,enc,H in itertools.product((.012,.03),(1,100,10000),(1,10)):
            v=evaluate(m,NOMINAL,tap,enc,H,1,0.)
            rows.append(dict(**id,tap=tap,encounters=enc,H=H,**v))
    # Rank timing at fixed optical assumptions, not score (uncoupled noise
    # would obscure mechanically viable cases).
    candidates=sorted((r for r in rows if r['tap']==.012),key=lambda r:r['t90_s'])[:6]
    candidates += [r for r in rows if r['t90_s']<=.01 and r not in candidates]
    for a in candidates:
        m=mirror(a['material'],a['kind'],a['pairs'],a['radius_um'],a['NA'])
        for side,area in itertools.product((8,32,128,1000),(1e-18,1e-16,1e-14)):
            v=evaluate(m,NOMINAL,a['tap'],a['encounters'],a['H'],side,area)
            distributed.append(dict(**{k:a[k] for k in ('material','kind','pairs','radius_um','NA','tap','encounters','H')},**v))
    # Explicit hypothetical 100%-reflecting 20nm film control, not material.
    ideal=[]
    for r,na,enc,H,side,area in itertools.product((.3,.6,1.2),(.25,.5),(1,100,10000),
                       (1,10),(1,32,1000),(1e-18,1e-16,1e-14)):
        if side==1 and area!=1e-18:continue
        m=mirror('tantala','quarter',6,r,na,True)
        ideal.append(dict(radius_um=r,NA=na,encounters=enc,H=H,
                          **evaluate(m,NOMINAL,.012,enc,H,side,area)))
    robust=[]
    for source, pool in [('realistic',distributed),('hypothetical',ideal)]:
        a=max(pool,key=lambda r:r['score'])
        m=mirror(a.get('material','tantala'),a.get('kind','quarter'),a.get('pairs',6),a['radius_um'],a['NA'],source=='hypothetical')
        for ang,offset,ratio in itertools.product((0.,60.,74.5),(0.,.02),(.001,.1)):
            geom=(NOMINAL[0],NOMINAL[1],.02,.5,ang,offset)
            v=evaluate(m,geom,a.get('tap',.012),a['encounters'],a['H'],a['side'],a['link_area_m2'],fixed_k=a['k_N_m'],ratio=ratio)
            robust.append(dict(source=source,angle_deg=ang,offset_deg=offset,ratio=ratio,**v))
    best=min(rows,key=lambda r:r['t90_s'])
    spatial=[]
    for area in (1e-18,1e-16,1e-14):
        m=mirror(best['material'],best['kind'],best['pairs'],best['radius_um'],best['NA'])
        v=evaluate(m,NOMINAL,best['tap'],best['encounters'],best['H'],32,area)
        spatial.append(dict(link_area_m2=area,kc_over_k=v['kc_N_m']/v['k_N_m'],
            **nonuniform(32,v['k_N_m'],v['kc_N_m'],v['mass_kg'],v['force_hot_N'],v['force_cold_N'])))
    # Stress a fixed material stack family. Radius and loss alternatives are
    # separate designs recalibrated only at the nominal incidence.
    winner=max(distributed,key=lambda r:r['score'])
    winner_spatial=nonuniform(winner['side'],winner['k_N_m'],winner['kc_N_m'],winner['mass_kg'],
                              winner['force_hot_N'],winner['force_cold_N'])
    # Perfect-overlap noiseless weak-direction ceiling near boundary.
    a=(1-winner['tap'])*(1-1e-4)**winner['H']
    for v in winner_spatial.values():
        v['boundary_dark_T_noiseless']=float(np.min(a*np.cos(4*np.pi*winner['H']/WL*winner['q_hot_m']*v['dark_max']/2)**2))
    stress=[]
    for rad,ext,extra,loss in itertools.product((1.2,4.,8.),(0.,1e-5,1e-4),
                                               (1.,3.),(1e-4,1e-3,.01)):
        m=mirror(winner['material'],winner['kind'],winner['pairs'],rad,winner['NA'],False,ext)
        m=dict(m,mass_kg=m['mass_kg']*extra)
        v=evaluate(m,NOMINAL,winner['tap'],winner['encounters'],winner['H'],winner['side'],
                   winner['link_area_m2'],loss=loss)
        mode_count=NOMINAL[0]*NOMINAL[1]/(550e-9)**2*np.pi*np.sin(np.deg2rad(75))**2
        stress.append(dict(radius_um=rad,extinction=ext,support_mass_factor=extra,loss=loss,
            diameter_thickness_ratio=m['aspect_diameter_over_thickness'],
            projected_area_ratio_two_pol=2*mode_count*np.pi*(rad*1e-6)**2/(NOMINAL[0]*NOMINAL[1]),
            R_min_dense=m['R_min_dense'],**v))
    cross=[cross_channel(x,.1,1.8,1,.012,1e-4) for x in (0,.001,.01,.03,.1,.3,1,10,100)]
    return dict(prior_summary=prior['summary'],mirrors=mirrors,local=rows,distributed=distributed,
        hypothetical=ideal,spatial=spatial,cross_angular=cross,robust=robust,stress=stress,winner_spatial=winner_spatial,summary=dict(
        mirror_cases=len(mirrors),local_cases=len(rows),local_timing_pass=sum(r['t90_s']<=.01 for r in rows),
        local_conditional=sum(r['conditional_pass'] for r in rows),
        local_exact_pass=sum(all(t['exact_local_score']>=1 for t in r['temperatures']) for r in rows),
        distributed_cases=len(distributed),distributed_timing_pass=sum(r['t90_s']<=.01 for r in distributed),
        distributed_conditional=sum(r['conditional_pass'] for r in distributed),
        ideal_cases=len(ideal),ideal_conditional=sum(r['conditional_pass'] for r in ideal),
        robust_realistic_pass=sum(r['conditional_pass'] for r in robust if r['source']=='realistic'),
        robust_ideal_pass=sum(r['conditional_pass'] for r in robust if r['source']=='hypothetical'),stress_cases=len(stress),stress_pass=sum(r['conditional_pass'] for r in stress),
        distributed_silver_pass=sum(r['conditional_pass'] and r['material']=='silver' for r in distributed),
        distributed_single_drive_pass=sum(r['conditional_pass'] and r['encounters']==1 for r in distributed),
        qualified=0))

def main():
    p=argparse.ArgumentParser();p.add_argument('--v40',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();result=run(json.loads(a.v40.read_text()))
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('GS_V410',json.dumps(result['summary']))

if __name__=='__main__':main()
