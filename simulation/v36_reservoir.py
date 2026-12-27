"""V36: reproducible conditional bounds, not a material qualification.
Input: exact V35.0 inverse.json and V35.1 microscopic.json from one run.
Outputs: audit and per-candidate redesign rows. Python 3.11+, NumPy.
"""
import argparse
import itertools
import json
import math
from pathlib import Path
import numpy as np

HB, E, ME, C, KB = 1.054571817e-34, 1.602176634e-19, 9.1093837e-31, 299792458., 1.380649e-23
RY, AB, KB_EV, COUL = 13.605693, .05291772109, 8.617333262e-5, 1.4399645478
TEMP = np.array([253.15,298.15,358.15])[:,None,None]
WL = np.array([400.,450.,550.,650.,700.])
EI = 1239.841984 / WL[None,:,None]
K = (2*np.pi/(WL[:,None]*1e-9)*np.sin(np.deg2rad(np.arange(0,76,5)))[None,:])[None,:,:]
L = 158.717102733e-6
RET_MIN = .9895707261527006

def exchange(mu, eps, factor):
    radius = AB*eps/(2*mu)
    binding = 4*RY*mu/eps**2
    return radius, binding, factor*binding*(radius*1e-3)**2

def thermal_exchange_bound(eps=1., factor=12., temperature=358.15):
    return 4*factor*RY**2*(AB*1e-3)**2/(eps**2*KB_EV*temperature)

def indirect_hartree(d_nm, eps, q_nm=0.):
    """Two parallel sheets, opposite unit charges separated by d.
    Fourier transform of 2*k/eps*(1/r-1/sqrt(r^2+d^2)).
    q=0 limit is 4*pi*k*d/eps, in eV um^2. Not an exchange or
    mode-selective kernel; ignores correlations and layer thickness.
    """
    if d_nm < 0 or eps < 1 or q_nm < 0:
        raise ValueError("invalid dipole parameters")
    form = d_nm if q_nm == 0 else -math.expm1(-q_nm*d_nm)/q_nm
    return 4*math.pi*COUL/eps*form*1e-6

def indirect_bound(eps=1., temperature=358.15):
    # Binding cannot exceed depth of attractive interlayer Coulomb well.
    # Necessary only: kinetic energy lowers binding further.
    d_max = COUL/(eps*KB_EV*temperature)
    return d_max, indirect_hartree(d_max,eps)

def fields(r, width_scale=1., q_scale=1.):
    """Reconstruct V35.0 sample fields, preserving archived assumptions."""
    e0 = 1239.841984/550-r['offset_eV']
    a=(HB*C/(r['index']*E))**2
    b=HB**2/(r['bare_mass']*ME*E)
    ec=np.sqrt(e0**2+a*K*K)
    ex=e0+r['detuning_eV']+.5*b*K*K+r['thermal_slope']*(TEMP-298.15)
    delta=ex-ec
    split=np.sqrt(delta**2+4*r['coupling_eV']**2)
    x=.5*(1-delta/split)
    er=(ec+ex-split)/2
    radial=(1-x)*(a/ec-a*a*K*K/ec**3)+x*b-2*r['coupling_eV']**2*(b*K-a*K/ec)**2/split**3
    transverse=(1-x)*a/ec+x*b
    curvature=np.minimum(radial,transverse)
    if np.any(curvature<=0) or np.any(er>EI):
        raise ValueError("ineligible dispersion")
    cap=curvature/(2*L**2*1.1*.193)
    mass=HB**2/(curvature*E*ME)
    back=r['forward']*np.exp(-(EI-er)*E/(KB*TEMP))
    q=r['Q']*q_scale
    gamma=(1-x)*ec*E/(HB*q)+x/r['lifetime']
    tau=1/(gamma+back*r['capture_loss']/(r['forward']+r['capture_loss']))
    density=(10/300)/(EI*E)*r['absorption']*r['forward']/(r['forward']+r['capture_loss'])*tau*1e-12
    rate=mass*ME*(x*r['D']*E)**2*KB*TEMP/(HB**3*1e-5*20000**2)
    retention=.9990537489138709/(1+rate*tau)
    width=x*np.maximum(r['width']*width_scale,HB/(r['lifetime']*E))+(1-x)*ec/q+HB*(back+rate)/E
    interaction=x*x*density
    # Exact normalized step response of the linear reversible capture/reservoir
    # system; rates are in s^-1 and illumination only changes source strength.
    a_rate=r['forward']+r['capture_loss']
    b_rate=gamma+back
    trace=a_rate+b_rate
    disc=np.sqrt((a_rate-b_rate)**2+4*r['forward']*back)
    fast=(trace+disc)/2
    slow=(a_rate*gamma+r['capture_loss']*back)/fast
    return width/(.49*interaction*retention),cap/interaction,retention,tau,step_unsettled(slow,fast,.01),step_unsettled(slow,fast,.1)

def step_unsettled(slow,fast,t):
    """Residual normalized reservoir step response (unit residual at t=0)."""
    slow,fast=np.asarray(slow),np.asarray(fast)
    delta=fast-slow
    with np.errstate(divide='ignore',invalid='ignore'):
        term=np.divide(-np.expm1(-delta*t),delta,out=np.full_like(delta,t,dtype=float),where=delta>0)
    return np.exp(-slow*t)*(1+slow*term)


def allocation_window(lo, hi):
    """Independent channels with total normalized power=1.
    For each wavelength choose w_i such that lo_i <= U*w_i <= hi_i.
    Bounds hold for all sampled angles/temperatures, fixed allocation.
    """
    lower=np.max(lo,axis=(0,2))
    upper=np.min(hi,axis=(0,2))
    return float(lower.sum()),float(upper.sum()),bool(np.all(lower<=upper)),lower,upper

def close(a,b):
    return math.isclose(a,b,rel_tol=2e-7,abs_tol=1e-13)

def audit_v35(inv,mic):
    src=inv['rows']; candidates=[r for r in src if r['proxy'] and r['required_U']<=1]
    for r in src:
        lo,hi,ret,*_=fields(r)
        l,h=float(lo.max()),float(hi.min())
        score=min(float(ret.min()/RET_MIN),h/l)
        if not all((close(l,r['required_U']),close(h,r['maximum_U']),close(score,r['score']),bool(score>=1)==r['proxy'])):
            raise ValueError("V35.0 row disagrees")
    if len(mic['rows']) != 60*len(candidates): raise ValueError("missing V35.1 rows")
    valid=[];physical_mass_valid=[];passes=0
    for i,r in enumerate(candidates):
        for j,(fraction,eps,factor) in enumerate(itertools.product((.05,.1,.25,.5),(1.,2.,4.,8.,16.),(1.,6.,12.))):
            row=mic['rows'][i*60+j]
            mu=r['bare_mass']*fraction
            rad,bind,u=exchange(mu,eps,factor)
            is_valid=bind>=KB_EV*358.15 and bind<1239.841984/550-r['offset_eV']+r['detuning_eV']
            proxy=is_valid and r['required_U']<=u<=r['maximum_U']
            ratio=u/r['required_U']
            if not (row['candidate']==i and all(close(row[k],v) for k,v in [('reduced_mass',mu),('dielectric',eps),('exchange_factor',factor),('radius_nm',rad),('binding_eV',bind),('U',u),('ratio',ratio)]) and row['valid']==is_valid and row['proxy']==proxy):
                raise ValueError("V35.1 row disagrees")
            if is_valid:
                valid.append(ratio)
                if fraction<=.25: physical_mass_valid.append(ratio)
            passes+=proxy
    return dict(inverse_rows=len(src),inverse_passes=sum(r['proxy'] for r in src),candidate_count=len(candidates),microscopic_rows=len(mic['rows']),valid=len(valid),passes=passes,best_ratio=max(valid),minimum_required_U=min(r['required_U'] for r in candidates),valid_mass_fraction_le_quarter=len(physical_mass_valid),best_ratio_mass_consistent=max(physical_mass_valid))

def redesign(inv,mic):
    audit=audit_v35(inv,mic)
    dmax,dip=indirect_bound()
    ex=thermal_exchange_bound()
    # Deliberately generous additive counterfactual, not a realizable
    # material (exchange and interlayer separation are not independent).
    budget=ex+dip
    rows=[]
    for i,r in enumerate(inv['rows']):
        # Actual hydrogenic exchange grid with physically admissible reduced
        # mass fraction (mu/M <= 1/4 for positive electron/hole masses).
        possible_exchange=[]
        for f,eps,c in itertools.product((.05,.1,.25),(1.,2.,4.,8.,16.),(1.,6.,12.)):
            _,b,u0=exchange(r['bare_mass']*f,eps,c)
            if KB_EV*358.15<=b<1239.841984/550-r['offset_eV']+r['detuning_eV']:
                possible_exchange.append(u0)
        for label,ws,qs in [('archived',1.,1.),('width_0.1x',.1,1.),('width_0.01x',.01,1.),('width_0.001x',.001,1.),('width_0.0001x',.0001,1.),('zero_pure_dephasing',0.,1.),('zero_pure_dephasing_100x_Q',0.,100.)]:
            lo,hi,ret,tau,on,off=fields(r,ws,qs)
            lower,upper,individual,l,u=allocation_window(lo,hi)
            equal_lower=5*float(lo.max())
            equal_upper=5*float(hi.min())
            memory=float(ret.min())>=RET_MIN
            timing=bool(np.max(on)<=.1 and np.max(off)<=.1)
            window=individual and lower<=upper and memory and timing
            matching=[u for u in possible_exchange if window and lower<=u<=upper]
            rows.append(dict(candidate=i,scenario=label,required_U=lower,maximum_U=upper,
                exchange_grid_overlap=bool(matching),exchange_grid_best_U=max(matching,default=None),
                necessary_d_nm_at_eps1=lower/(4*math.pi*COUL*1e-6),
                equal_required_U=equal_lower,equal_maximum_U=equal_upper,
                equal_window=bool(memory and timing and equal_lower<=equal_upper),
                allocation_window=bool(window),min_retention=float(ret.min()),
                max_lifetime_s=float(tau.max()),optimistic_budget=budget,
                eta=budget/lower,budget_overlap=bool(window and lower<=budget),
                timing_pass=timing,worst_on_unsettled=float(on.max()),worst_off_unsettled=float(off.max()),
                min_power_fractions=(l/lower).tolist()))
    summaries={}
    for label in sorted(set(r['scenario'] for r in rows)):
        group=[r for r in rows if r['scenario']==label]
        eligible=[r for r in group if r['allocation_window']]
        summaries[label]=dict(count=len(group),allocation_windows=len(eligible),
            equal_windows=sum(r['equal_window'] for r in group),
            budget_overlaps=sum(r['budget_overlap'] for r in group),
            exchange_bound_overlaps=sum(r['allocation_window'] and r['required_U']<=ex for r in group),
            exchange_grid_overlaps=sum(r['exchange_grid_overlap'] for r in group),
            direct_bound_overlaps=sum(r['allocation_window'] and r['required_U']<=dip for r in group),
            timing_passes=sum(r['timing_pass'] for r in group),
            best=min(eligible,key=lambda r:r['required_U'],default=None))
        if summaries[label]['best'] is not None:
            summaries[label]['best_parameters']=inv['rows'][summaries[label]['best']['candidate']]
    return dict(audit=audit,bounds=dict(temperature_K=358.15,exchange_eV_um2=ex,
        interlayer_max_separation_nm=dmax,interlayer_hartree_eV_um2=dip,
        optimistic_additive_eV_um2=budget,
        dipole_ratio_at_inverse_length=indirect_hartree(dmax,1.,1/(L*1e9))/dip),
        scenarios=summaries,rows=rows,limitations=[
        'Independent spectral reservoirs; ideal lossless allocation of fixed incident power among five sampled wavelengths, not actual broadband scattering or pooling. Angle and temperature are alternative scenarios.',
        'Interlayer Hartree is a positive nearly local direct interaction; it does not supply the compensated nonlocal selectivity kernel. Additive budget combines incompatible optimistic limits only as a diagnostic.',
        'The zero-dephasing and 100x Q scenarios are inverse targets, not realizable materials; retain lifetime, acoustic and back-transfer broadening. Capture, Q, widths and momentum transfer remain unvalidated.',
        'Timing gate uses exact linear capture/reservoir population step response, not optical settling; 90% rise by 10 ms and recovery by 100 ms.',
        'No computed reflection, background selectivity, optical passivity or physical qualification.'] )

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--inverse',type=Path,required=True)
    p.add_argument('--microscopic',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    d=redesign(json.loads(a.inverse.read_text()),json.loads(a.microscopic.read_text()))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(d,allow_nan=False))
    print('GS_V360',json.dumps({k:v for k,v in d.items() if k!='rows'},allow_nan=False))
if __name__=='__main__':
    main()
