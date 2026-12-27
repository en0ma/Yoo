"""V37: conditional consistency audit of V36's 100x narrowing survivors.
No material qualification. NumPy only. Energy widths are FWHM (eV).
"""
import argparse
import json
import math
from pathlib import Path
import numpy as np
import v36_reservoir as v36

HB_EV = v36.HB / v36.E
LIMIT = .06246722569464212
COMP = .51
SHORT_UM = .025
LONG_UM = v36.L * 1e6
EXPECTED = 40


def detailed_back(forward, gap, temperature, degeneracy=1.):
    """Aggregate C/R degeneracy ratio; equal rates at thermal equilibrium."""
    if forward <= 0 or degeneracy <= 0 or np.any(temperature <= 0):
        raise ValueError("invalid detailed-balance parameters")
    return forward * degeneracy * np.exp(-gap / (v36.KB_EV * temperature))


def lorentz_absorption_bound(gap, width):
    """Optimistic single isolated pole, one port, critical coupling.
    Even at critical coupling the detuned absorbed fraction is bounded by this.
    """
    return 1 / (1 + (2 * gap / width)**2)


def poles(ec, ex, g, gc, gx):
    """Complex poles of passive coupled oscillators; widths = -2 Im(E)."""
    a, b = ec - .5j*gc, ex - .5j*gx
    root = np.sqrt((b-a)**2+4*g*g)
    root = np.where(root.real < 0, -root, root)
    return (a+b-root)/2, (a+b+root)/2


def kernel(q, omega=0., tau=0.):
    """Retarded attractive Gaussian mediator, instantaneous repulsive Gaussian.
    Convention exp(-i omega t); q in um^-1. Not a material derivation.
    """
    return np.exp(-.5*(LONG_UM*q)**2) - COMP*np.exp(-.5*(SHORT_UM*q)**2)/(1-1j*omega*tau)


def angular_ratio(omega=0., tau=0.):
    # The cross/self criterion uses complex dynamic coefficients at same omega.
    q = np.geomspace(2*np.pi/.7*np.sin(np.deg2rad(.1)),
                     2*np.pi/.4*np.sin(np.deg2rad(75)), 20001)
    v0 = kernel(0.,omega,tau)
    return float(np.max(np.abs(1+kernel(q,omega,tau)/v0)))


def ou_exponent(t, sigma, tau):
    """Classical Gaussian OU frequency noise: <exp(-i integral dE/hbar)>."""
    z = t/tau
    # Stable small z expansion for z - 1 + exp(-z).
    f = np.where(z < 1e-3, z*z*(.5-z/6+z*z/24), z+np.expm1(-z))
    return (sigma*tau/HB_EV)**2*f


def coherence_width(width, sigma, tau):
    """Equivalent 2*hbar/T2 from e^-1 coherence, not a Voigt FWHM."""
    upper = 2*HB_EV/width
    lower = np.zeros_like(upper)
    for _ in range(64):
        mid = (lower+upper)/2
        below = width*mid/(2*HB_EV) + ou_exponent(mid,sigma,tau) < 1.
        lower = np.where(below,mid,lower)
        upper = np.where(below,upper,mid)
    return 2*HB_EV/upper


def dispersion(r):
    e0 = 1239.841984/550-r['offset_eV']
    a=(v36.HB*v36.C/(r['index']*v36.E))**2
    b=v36.HB**2/(r['bare_mass']*v36.ME*v36.E)
    k=v36.K
    ec=np.sqrt(e0**2+a*k*k)
    ex=e0+r['detuning_eV']+.5*b*k*k+r['thermal_slope']*(v36.TEMP-298.15)
    delta=ex-ec
    g=r['coupling_eV']
    split=np.sqrt(delta**2+4*g*g)
    x=.5*(1-delta/split)
    er=(ec+ex-split)/2
    radial=(1-x)*(a/ec-a*a*k*k/ec**3)+x*b-2*g*g*(b*k-a*k/ec)**2/split**3
    trans=(1-x)*a/ec+x*b
    curvature=np.minimum(radial,trans)
    if np.any(curvature <= 0) or np.any(er>v36.EI):
        raise ValueError("ineligible dispersion")
    return ec,ex,x,er,curvature


def evaluate(r, u, bare_width=1e-7, Q=None, lifetime=None, degeneracy=1., D=None,
             capture='separate', mediator_tau=None, width_polariton_floor=0.):
    """Linked linewidth and population lifetime, with all other V36 proxies retained.
    Direct capture is an optimistic upper bound bypassing the two-state precursor.
    """
    ec,ex,x,er,curv=dispersion(r)
    gap=v36.EI-er
    q=r['Q'] if Q is None else Q
    tx=r['lifetime'] if lifetime is None else lifetime
    gc=ec/q
    gx=max(bare_width,HB_EV/tx)
    pole,_=poles(ec,ex,r['coupling_eV'],gc,gx)
    # Keep the V36 weak-loss Hopfield mixing as control; exact poles are logged.
    width0=x*gx+(1-x)*gc
    gamma=(1-x)*gc/HB_EV+x/tx
    rate=v36.HB**2/(curv*v36.E)*(x*(r['D'] if D is None else D)*v36.E)**2*v36.KB*v36.TEMP/(v36.HB**3*1e-5*20000**2)
    f,c=r['forward'],r['capture_loss']
    back=detailed_back(f,gap,v36.TEMP,degeneracy)
    flux=(10/300)/(v36.EI*v36.E)*1e-12
    if capture=='separate':
        tau=1/(gamma+back*c/(f+c))
        absorb=np.full_like(gap,r['absorption'])
        yield_density=absorb*f/(f+c)*tau
        tr=f+c+gamma+back
        fast=(tr+np.sqrt((f+c-gamma-back)**2+4*f*back))/2
        slow=((f+c)*gamma+c*back)/fast
        on=v36.step_unsettled(slow,fast,.01)
        off=v36.step_unsettled(slow,fast,.1)
    elif capture=='single_pole':
        # No precursor: no back-transfer channel or its broadening. Give
        # every absorbed photon a reservoir particle; no extra capture loss.
        back=np.zeros_like(gap)
        tau=1/gamma
        absorb=np.minimum(r['absorption'],lorentz_absorption_bound(gap,width0+HB_EV*rate))
        yield_density=absorb*tau
        on=np.exp(-.01/tau)
        off=np.exp(-.1/tau)
    else:
        raise ValueError("unknown capture")
    density=flux*yield_density
    ret=.9990537489138709/(1+rate*tau)
    width=np.maximum(width0+HB_EV*(back+rate),width_polariton_floor)
    cap=curv/(2*v36.L**2*1.1*.193)
    sigma=np.zeros_like(width)
    if mediator_tau is not None:
        # Classical Gaussian equilibrium coordinate from F=A z^2/(2 G)+z N.
        # G = attractive polariton interaction coefficient (eV um^2).
        # A is deliberately large: one coherence disk, not microscopic local noise.
        area=np.pi*LONG_UM**2
        sigma=np.sqrt(v36.KB_EV*v36.TEMP*COMP*x*x*u/area)
        width=coherence_width(width,sigma,mediator_tau)
    lo=width/(.49*x*x*density*ret)
    hi=cap/(x*x*density)
    lower,upper,individual,l,h=v36.allocation_window(lo,hi)
    gates=dict(resource=bool(individual and lower<=u<=upper),
               retention=bool(ret.min()>=v36.RET_MIN),
               timing=bool(on.max()<=.1 and off.max()<=.1))
    return dict(required_U=lower,maximum_U=upper,**gates,
                proxy=all(gates.values()),max_tau_s=float(tau.max()),
                min_retention=float(ret.min()),min_absorption=float(absorb.min()),
                max_absorption=float(absorb.max()),min_gap_eV=float(gap.min()),
                max_gap_eV=float(gap.max()),max_back_s=float(back.max()),
                min_X=float(x.min()),max_X=float(x.max()),
                max_density_um2=float(density.max()),
                max_width_eV=float(width.max()),max_noise_eV=float(sigma.max()),
                pole_width_relative_error=float(np.max(np.abs(-2*pole.imag-width0)/width0)),
                min_power_fractions=(l/lower).tolist())


def width_ceiling(r,u):
    # Width monotonic at fixed lifetime, Q, absorption and transfer rates.
    if not evaluate(r,u,0.)['proxy']:
        return 0.
    lo,hi=0.,.01
    for _ in range(50):
        mid=(lo+hi)/2
        if evaluate(r,u,mid)['proxy']:
            lo=mid
        else:
            hi=mid
    return lo


def saha_bound_fraction(total, mu, binding, temperature=358.15):
    """2D nondegenerate thermal e-h-X equilibrium, unit spin degeneracies.
    total = pair density (um^-2); not a bound on driven nonequilibrium polaritons.
    """
    K=(mu*v36.ME*v36.KB*temperature/(2*np.pi*v36.HB**2)*1e-12
       *np.exp(-binding/(v36.KB_EV*temperature)))
    # n_free^2=K*(total-n_free); stable solution for bound fraction.
    free_fraction=2/(1+np.sqrt(1+4*total/K))
    return total/K*free_fraction**2


def exchange_matches(r,low,high):
    matches=[]
    for f in (.05,.1,.25):
        for eps in (1.,2.,4.,8.,16.):
            for factor in (1.,6.,12.):
                a,b,u=v36.exchange(r['bare_mass']*f,eps,factor)
                if v36.KB_EV*358.15<=b<1239.841984/550-r['offset_eV']+r['detuning_eV'] and low<=u<=high:
                    matches.append(dict(fraction=f,dielectric=eps,factor=factor,radius_nm=a,binding_eV=b,U=u))
    return matches


def run(v36_data, inverse):
    selected=[r for r in v36_data['rows'] if r['scenario']=='width_0.01x' and r['exchange_grid_overlap']]
    if len(selected)!=EXPECTED or len({r['candidate'] for r in selected})!=EXPECTED:
        raise ValueError("unexpected survivor cohort")
    scenarios={'control':{},'narrow_1ueV':{'bare_width':1e-6},
               'ws2_7meV':{'bare_width':.007},
               'trapped_polariton_1.2meV':{'width_polariton_floor':.0012},
               'lifetime_1us':{'lifetime':1e-6},
               'D_1eV':{'D':1.},'Q_1e10':{'Q':1e10},'Q_1e8':{'Q':1e8},
               'degeneracy_10':{'degeneracy':10.},
               'degeneracy_1000':{'degeneracy':1000.},
               'degeneracy_1e6':{'degeneracy':1e6},
               'degeneracy_1e12':{'degeneracy':1e12},
               'same_pole_capture':{'capture':'single_pole'},
               'mediator_1ps':{'mediator_tau':1e-12},
               'mediator_1ns':{'mediator_tau':1e-9},
               'mediator_1us':{'mediator_tau':1e-6},
               'mediator_1ms':{'mediator_tau':1e-3},
               'fast_mediator_deg10':{'mediator_tau':1e-12,'degeneracy':10.},
               'fast_mediator_deg1000':{'mediator_tau':1e-12,'degeneracy':1000.},
               'optimistic_combined':{'bare_width':1e-6,'Q':1e10,'lifetime':1e-6,'degeneracy':1e6}}
    rows=[]
    for c in selected:
        r=inverse['rows'][c['candidate']]
        u=c['exchange_grid_best_U']
        matches=exchange_matches(r,c['required_U'],c['maximum_U'])
        if not matches or not v36.close(max(m['U'] for m in matches),u):
            raise ValueError("exchange provenance mismatch")
        results={name:evaluate(r,u,**kw) for name,kw in scenarios.items()}
        control=results['control']
        if not control['proxy'] or not v36.close(control['required_U'],c['required_U']) or not v36.close(control['maximum_U'],c['maximum_U']):
            raise ValueError("V36 control mismatch")
        # Scan, not assume monotonicity: Q may eventually violate timing/stability.
        q_grid=np.geomspace(1e8,1e14,121)
        feasible_q=[float(q) for q in q_grid if evaluate(r,u,Q=q)['proxy']]
        for m in matches:
            m['scenario_passes']={name:evaluate(r,m['U'],**kw)['proxy'] for name,kw in scenarios.items()}
            m['saha_fraction_at_optimistic_full_power_density']=float(saha_bound_fraction(
                control['max_density_um2'],r['bare_mass']*m['fraction'],m['binding_eV']))
            # Alternative thermalized-pair architecture: even multiplying density
            # by its maximum equilibrium bound fraction gives a necessary test.
            m['saha_necessary_overlap']=bool(control['required_U']<=m['U']*m['saha_fraction_at_optimistic_full_power_density'])
        # Material-class mass benchmark: measured WSe2 reduced mass .2 me,
        # minimum possible total mass .8 me. Idealized eps=4, C=12; NOT
        # a WSe2 material prediction (non-hydrogenic screening in reality).
        heavy=dict(r,bare_mass=.8)
        _,binding_heavy,u_heavy=v36.exchange(.2,4.,12.)
        mass_test=evaluate(heavy,u_heavy)
        mass_test.update(U=u_heavy,binding_eV=binding_heavy)
        rows.append(dict(candidate=c['candidate'],parameters=r,exchange_matches=matches,
                         mass_benchmark=mass_test,
                         width_ceiling_eV=width_ceiling(r,u),
                         Q_scan_min=min(feasible_q,default=None),
                         Q_scan_max=max(feasible_q,default=None),scenarios=results))
    summaries={}
    for name in scenarios:
        group=[r['scenarios'][name] for r in rows]
        summaries[name]=dict(count=len(group),proxy_passes=sum(x['proxy'] for x in group),
            any_exchange_passes=sum(any(m['scenario_passes'][name] for m in r['exchange_matches']) for r in rows),
            exchange_variant_passes=sum(m['scenario_passes'][name] for r in rows for m in r['exchange_matches']),
            resource_passes=sum(x['resource'] for x in group),retention_passes=sum(x['retention'] for x in group),
            timing_passes=sum(x['timing'] for x in group),min_required_U=min(x['required_U'] for x in group),
            max_required_U=max(x['required_U'] for x in group),
            max_absorption=max(x['max_absorption'] for x in group))
    dynamic=[dict(tau_s=t,static_ratio=angular_ratio(),ratio_at_100Hz=angular_ratio(2*np.pi*100,t))
             for t in (1e-12,1e-9,1e-6,1e-4,1e-3,1e-2)]
    # 100 Hz is an illustrative angular-kernel modulation frequency, not
    # equivalent to the population step-response constraint.
    low,high=0.,.001
    for _ in range(50):
        mid=(low+high)/2
        if angular_ratio(2*np.pi*100,mid)<=LIMIT:
            low=mid
        else:
            high=mid
    return dict(rows=rows,summary=summaries,nonlocal_dynamic=dynamic,
        dynamic_tau_ceiling_100Hz_s=low,
        mass_benchmark_passes=sum(r['mass_benchmark']['proxy'] for r in rows),
        mass_benchmark_min_required_U=min(r['mass_benchmark']['required_U'] for r in rows),
        saha_necessary_candidate_overlaps=sum(any(m['saha_necessary_overlap'] for m in r['exchange_matches']) for r in rows),
        saha_necessary_variant_overlaps=sum(m['saha_necessary_overlap'] for r in rows for m in r['exchange_matches']),
        positive_kernel_min_coherent_cross_self=1.,
        Q_scan=dict(min=1e8,max=1e14,points=121),qualified=0)


def main():
    p=argparse.ArgumentParser()
    for key in ('v36','inverse','output'):
        p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args()
    d=run(json.loads(a.v36.read_text()),json.loads(a.inverse.read_text()))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(d,allow_nan=False,indent=2)+'\n')
    print('GS_V370',json.dumps({k:v for k,v in d.items() if k!='rows'},allow_nan=False))

if __name__=='__main__':
    main()
