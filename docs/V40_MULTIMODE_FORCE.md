# V40 — collective multimode force with independent readout

Research diagnostic, not an automotive or material qualification. Base PR #1
en0ma/Yoo, commit c0195aa8e8c6e0507c821d12c446a2c078f5198b, CI 52067022683,
artifact 17959476496; archived ZIP SHA256
19c4a95edf2ca6fb545467918fe84250fea36e7e68f0e6a6a85035708a3b4069.
The artifact was downloaded and checked, 102 jobs passed, V39 CI's 13 tests
passed; previously compared 94,845 numeric leaves, 79 differences outside
rtol 2e-7/atol 1e-13, zero decision changes. Current PR head and V39 source
blob hashes rechecked before research.

## Scope and retained targets

10 lux / 300 lm/W as an illustrative 0.033333 W/m², ≥50% matched glare
reflection, ≥95% useful background and weak-light matched transmission,
10 ms rise / 100 ms recovery, 400–700 nm, 253.15–358.15 K, ultimate 0–75°
both polarizations. No external pump, feedback, disposable preload or
ultranarrow population reservoir. The architecture is a diagnostic for
the collective-power escape route left open by V39, not a relaxation of
the simultaneous optical requirements. Each case tests a 31-point wavelength
mesh and three temperatures; no continuum angular/polarization proof.
Weak selected direction also tested at 0.1 of the glare intensity, while
the separate background remains, a stronger cold test than V39.

V39 135 leverage and 137 binary ideal passes: at fixed displacement and
mass, a tap f reduces stiffness by f and increases t90 by 1/sqrt(f);
1%, 3%, 5% taps leave 75/135 timing-only possible in each diagnostic.
Binary optical work scaled by f leaves 68, 68, 85/137 above ln19 kT, a
bias-only screen, not a detailed balance rerun. V40 does not repeat the
Kerr, preloaded buckling or critical slowing searches.

## Independent collection and readout

Each tile has a rectangular pupil and an ideal rank-one spatial projector P
onto a fixed angular channel. Finite Gaussian angular mixture gives first
and second pupil-overlap moments G,B,G2,B2 as in V39. N physically distinct
tiles preserve each local optical mode; no funneling N incoherent modes
into a single diffraction-limited port. Selected power for glare/background
is evaluated before the tap, equal power per sampled wavelength, both
polarizations granted identical ideal response. Incident power normal to
the ray is I*A*cos(theta). This is an optimistic perfect fill/registration
and relay assumption, no physical multi-angle bank built.

A tap f directs selected power into a separate moving-mirror path, never
credited as matched reflection. It may reflect into an auxiliary direction
or incur path losses. The untapped signal encounters a reciprocal
balanced MZI with selected-port amplitudes
t=sqrt((1-f)*through)*cos(phi/2), r=-i sqrt((1-f)*through)*sin(phi/2).
Unselected orthogonal complement is transmitted identically. Both
selected-port power deficit and tap go into explicit auxiliary ports,
so no power duplication. The balanced differential readout is granted
zero mean generalized force from equal opposing arm actions; actual
force noise and asymmetric backaction need a device-level design.

Sequential mirror drive encounters n with fractional power loss l give
G_eff=(1-(1-l)^n)/l (n when l=0). F=2 f P_selected G_eff/c for an
ideal fully reflecting moving mirror, with opposite momentum carried by
fixed supports. No resonant enhancement assumed: repeated encounters
must be physically routed. A 1 mm round trip gives 2 mm per encounter,
so 10,000 drive encounters consume 20 m path per independent channel;
this is not a device layout. Loss in the separate readout is (1-l)^H
for H readout encounters. Mechanical phase slope is 4pi H/lambda.

m=rho A, k=F_hot/q_target, q_target=phi700*700nm/(4pi H), cold force
from 0.1 glare plus same background. No independent calibration by
temperature. Critical damping b=2sqrt(mk) gives exact mean step response
with residual (1+omega*t)exp(-omega*t). The conditional gates require
90% displacement within 10 ms as well as actual matched R>=.5 at 10 ms,
cold and recovery matched T>=.95 (at 100 ms), steady bright R and
simultaneous useful T. Equipartition var(q)=kBT/k. Thus F,m,k scale
linearly with N, t90 independent of N, thermal rms scales N^-1/2.
This is the central improvement over V39's one-mode limit and the
central remaining inertial bottleneck.

For Gaussian position, E[cos(phi/2)]=cos(mean_phi/2)exp(-var_phi/8),
E[cos²(phi/2)]=(1+cos(mean_phi)exp(-var_phi/2))/2.
R_match=E[|r|²]G2,
T_match=1+2(E[t]-1)B+(1-2E[t]+E[t²])B2.
The uncertain phase does not create energy and matched reflection may
be less than total rejected power. Over the first-lobe mechanical rise,
T is quadratic in cos(phi/2); evaluate its exact constrained minimum,
including the vertex, rather than only endpoints. Auxiliary closure
tested at each wavelength. Also calculate one-sided Poisson drive
force PSD S_F=8 h nu P_tap G_eff²/c²; equivalent temperature S_F/(4 b kB)
is recorded but not included in pass gates. Broadband bunching,
readout force noise and nonuniform mechanical motion not accounted for.

## Numerical results

5,184 ideal mirror rows (8 geometries, 4 tile counts, 3 areal masses,
3 drive and 3 readout encounter counts, 3 taps, 2 losses).
Only 3 pass all three temperatures; none without force enhancement,
none with per-encounter loss 1e-4 on this coarse grid, no same-mode
or 74.5° passes. Three coarse passes have N=1e6, A=.0048 m²,
rho=1e-6 kg/m², G=10000, H=1, tap=.01, loss=0; one is 1° separation,
two are .5° with zero/.02° offset. Best coarse case .5° separation,
.02° offset, normal: t90=9.642 ms, Rsteady=.65297, R10=.68744,
T_hot=.97607, T_weak=.95478 at 358.15 K. Thermal rms 2.516 nm,
force 9.943e-11 N; 2.24e-5 K Poisson-equivalent drive noise.
Single drive+readout encounter strongest timing case has t90 >=.5218 s,
no conditional pass.

140 focused phase/tap/loss rows, 58 conditional (40 nonzero-loss).
All refine the same 1e6-tile, rho=1e-6, 10000-drive encounter, H=1
hypothesis. Best at loss 1e-4: tap .012, phi700=1.8, effective passes
6321.39, t90=9.657 ms; Rsteady=.58120, R10=.51350,
useful T=.98308, weak T=.96414 at 358.15 K.
Four best designs (one per loss) hold stiffness fixed across 12 trials
each, 0/4 all pass; each retains 2/12 trials. This is not global optimization.
A fixed bank for entire 0–75° would need many channels, and a 160x30 um
tile supports an order-of-magnitude 46,511 transverse modes per polarization
at 550 nm over the 75° cone (A*pi*sin²75/lambda²), not necessarily distinct
physical actuators. Replicated 20 m optical drive paths across 1e6 tiles
would total 20,000 km optical path; no demonstrated packing strategy.
Common actuator does not preserve selectivity if different angle channels
share it. The full aperture power is summed only for the selected mode
of each disjoint tile.

## Material sanity check

A symmetric lossless dielectric slab n=2 in air at normal incidence has
interface power reflectivity r0=((n-1)/(n+1))² and film reflectivity
R=4 r0 sin²(delta)/[(1-r0)²+4 r0 sin²(delta)],
delta=2pi*n*d/lambda. Maximum R=.36, not an ideal mirror.
Use 20/50/100/200 nm thickness, illustrative density 3100 kg/m³,
full-area moving film, transmitted power leaves the drive loop, giving
R*sum_{j=0}^{G-1}[R*(1-loss)]^j per incident photon.
480 rows, zero pass. Best normalized score .1010, t90=.0990 s while
readout H=10000 makes signal throughput very poor. This is a specific
uncoated slab / loop architecture, not a universal constraint on
arbitrarily structured mirrors; the extremely low rho corresponding
to a nominal .323 nm film is not a demonstrated reflective membrane.
Real films and mirrors require dispersive optical constants, polarization,
fabrication, support mass and mechanical-mode analysis.

Literature:
- Nair, Naesby & Dantan, *Optomechanical characterization of silicon
  nitride membrane arrays*, Optics Letters 42, 1341–1344 (2017),
  https://doi.org/10.1364/OL.42.001341. Experimental arrays of two
  high-tensile 100 nm SiN membranes, not meter-scale million-tile drives.
- Zwickl et al., *High quality mechanical and optical properties of
  commercial silicon nitride membranes*, APL 92, 103125 (2008),
  https://doi.org/10.1063/1.2884191. Optical loss and mechanical quality
  characterization, not permission to assume perfect broadband mirrors.
- Aspelmeyer et al., *Cavity optomechanics*, RMP 86, 1391 (2014),
  https://doi.org/10.1103/RevModPhys.86.1391. Radiation pressure, motion,
  noise and dynamical backaction.

No demonstrated candidate meets all original targets. Next experiments:
explicit low-mass independently routed reflective force paths and
distributed mechanical modes with finite propagation, then independent
angular channels and coherent image relay. No active controller, no
unacknowledged optical gain. Temperature-dependent thermal expansion,
elasticity, support geometry, manufacturing and road vibration are still
unmodeled. Screening count is not proof against every passive architecture.

## Reproduce

python -m unittest discover -s simulation -p 'test_v40_multimode_force.py' -v
python simulation/v40_multimode_force.py --v39 v39.json --output results/v40.json

CI job consumes same-run V39 artifact and outputs v400-multimode-force.
No remote changes made until separately approved.
