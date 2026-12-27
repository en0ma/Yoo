# V38 — passive modal architectures without an ultranarrow population reservoir

Base en0ma/Yoo PR #1, commit 7e1a5481f7becea3c1fb0239ca85456d935986dc,
CI run 52049052908. Research screens, no vehicle/material qualification.
All new models are deliberately idealized. No feedback to the repository
until separately approved.

## Provenance and prior research

V37 ZIP 17951571953 SHA-256 d0045cf0068068d797acac4a251be272e08456223ebf809fe0816525b6de630b;
V36 input ZIP 17951399246 SHA-256 333136c061afbf37d0f70d1b96f103bca4fd83c548d4e4f65c6ed051e332308a;
V35.0 input 17951936557 SHA-256 d50259f062cc71371d6b03f57da6d3bd72e01587e05e4dc46c866ca5f2c4a96b.
All downloaded hashes agree with GitHub metadata. V37 v37.log is the
numerical execution log (GS_V370 summary). The first-page Actions job listing
does not expose the V37 job ID; the full infrastructure job log was not
retrieved. Workflow status success is verified. The stored V37 source
and workflow blobs match the pinned remote HEAD. Recomputed V37 using
the same V36 and V35.0 artifacts: 18,615 floating values, 545 non-bitwise
differences, zero discrepancies at rtol=2e-7, atol=1e-13, and identical
nonfloat values/pass flags. Max absolute difference 1.4552e-11 on a 45997
value; max relative discrepancy 12.1% on a ~1.8e-14 pole-width error
diagnostic (absolute 2.22e-15), not a material result. Local V36/V37 tests
15/15 passed. Original V37: 40 control survivors, 116 variants,
0 qualified; 1 ps mediator conditionally retained 40, 1 ns retained 0.

Audit of commit history through V35.1, pinned workflow through V37, prior
artifacts (all seven named ZIP digests confirmed in current run):

| Prior artifact | Cases and result | V38 delta |
|---|---|---|
| 17951188632 V25 | 54 Kerr cases, 6 conditional, 0 local cross-2; same-mode label ambiguity | covariance discrimination bound for arbitrary frozen passive effects |
| 17951636393 V25.4 | 144 channel cases, 30 ideal proxy passes | finite angular mixtures, not two plane waves |
| 17951686196 V25.5 | 180 coherent cases, 72 passes, 0 qualified | simultaneous finite incoherent power, matched-image modes over five wavelengths |
| 17951522523 V25.6 | 1728 physical focusing cases, zero reference passes | 2D mode radiance budget tied to distributed router power and finite interaction path |
| 17950614673 V32.3 | sheet-specific cross/self bound .062467 | arbitrary positive optical effect, no specified sheet/kernel |
| 17951378040 V32.5 | 51,840 Gaussian-kernel cases, 5132 proxy passes, zero equal-width same-direction | optimum over all passive frozen response effects, not a prescribed Gaussian response |
| 17951059093 V32.7 | 19,440 quartic kernel cases, 8 proxy passes, zero positive-semidefinite kernel passes | no compensating reservoir or negative Fourier interaction required |

Earlier V25.7–V26.x resonators, channel packing, tolerance, aperture and
étendue were already studied; no claim that Kerr or DFT sorting itself is new.
V30–V35 electron/orbital, cooperative population, thermal kinetics and
polariton linewidth models (pinned workflow prior jobs) remain rejected
or conditional. V38 introduces a different distributed interferometric
device and a collective Maxwell-stress mechanical benchmark. The
statistical/coherence bounds are new relative to the audited mechanisms.

## Fixed target and scope

Inherit 10 lux / 300 lm/W as an illustrative 0.033333 W/m^2 glare at the
device, not a universal lux-to-irradiance conversion. Five wavelengths
400/450/550/650/700 nm, R_glare >=0.50, T_weak >=0.95 (normalized
ideal relay, same matched output mode, also weak alone), background
ratios .001 and .1, population-style rise/recovery targets 10/100 ms,
temperature upper end 358.15 K. These are historical diagnostic targets.
Do not assume an angular guard band that excludes same-direction
background by spec. The study varies finite Gaussian angular sigmas
.02/.1/.5 degrees and separation 0/.1/.5/1 degrees, with representative
0 and 60 degree incidence; convergence near 74.5 degrees. A full
0–75 degree, TE/TM, both polarizations, temperature interval and actual
glazing transmission/reflection/haze qualification is still required.
The network calculations are 2D separable square pupils in transverse
direction cosines, paraxial around the chosen incidence angles.

## 1. Mode distinguishability independent of a particular material

For an incoherent angular mixture, normalize source cross-spectral density
matrices g,b to trace one. At one wavelength and a fixed operating state,
any linear passive rejection map R satisfies E=R†R with 0<=E<=I.
With desired background leakage <=beta=.05 (even counting all nontransmitted
power as potentially available for rejection), glare removal obeys

    Tr(E g) <= min_{lambda>=0} [lambda beta + Tr (g-lambda b)_+].

Proof: Tr(E g)=Tr(E(g-lambda b))+lambda Tr(E b), and the first term is
maximized by projecting onto the positive eigenspace. The dual is tight
for finite-dimensional unconstrained positive effects (convex interpolation
of adjacent projector solutions when needed). The implementation obtains
a numerical upper bound and feasible lower value by bisection; it is not
a claim that a physical relay can realize that projector at every
wavelength. Identical states give <=.05. Orthogonal states can reach 1.
If b=eta*g+(1-eta)*b_other then eta*Tr(Eg)<=.05, so eta<=.10 is necessary
for 50% rejection. This is independent of the old sheet cross/self ratio.
The result applies to *frozen linear passive scattering of incoherent
states*, not to arbitrary driven nonlinear time-dependent scattering,
tagged source identity, or phase conjugating gain. For a given incident
field, source labels by themselves cannot be observables.

Finite 1D pupil: g(x,x')=exp[-(2 pi sigma (x-x')/lambda)^2/2]/L after
integrating a Gaussian distribution in transverse direction cosine;
b adds exp[i 2 pi Deltaq (x-x')/lambda], Deltaq=sin(theta+sep)-sin(theta).
The common y state cancels in the optimum bound. Midpoint sample the
finite pupil, compress only numerical null eigenmodes, bound discarded
trace conservatively; quadrature convergence is tested at selected points.
Gaussian paraxial distribution has formal infinite tails; for these
small widths at interior incidence the nonphysical tails are negligible.
The reported bound is for the sampled operator, not rigorous all-angle
continuous Maxwell inequality.

## 2. Distributed two-path nonlinear network, simultaneous incoherent beams

At a fixed phase, use a reciprocal, lossless two-port hybrid:

    t=(1+exp(i phi))/2, r=(1-exp(i phi))/2;
    S=[[t,r],[r,t]], S†S=I, S=S^T.

Equal attenuation on both arms preserves passivity, |t|²+|r|²=loss_power.
A physical arrangement would still need a reciprocal relay returning the
rejection port to the desired free-space reflection direction. No
circulator, isolator, pump, source-specific gating or feedback assumed.
A nonlinear Mach-Zehnder-type router differs from prior Kerr sheet cubic
reflection. The nonlinear scalar phase is calculated for the **sum** of
both source powers in a mode, never its arbitrary decomposition.
For each wavelength compute the 2D unitary DFT amplitudes of sampled
angular rays, integrate independent Gaussian weights, and form the
actual channel intensities p_g,p_b. Each wavelength has exactly 1/5 of the
incident power. In the spectrally isolated route only its own power drives
the phase; in the pooled route grant ideal common channel registration and
all five contributions drive it. The fixed DFT bin offset 0/.5 probes
alignment sensitivity; the coordinate frame is centered at the sampled
glare angle (ideal case-specific alignment, not a demonstrated passive device
tracking glare anywhere in the full field). No apodization or arbitrary
per-bin extra optical power. Phase phi_j=(550 nm/lambda)*phase550*(p_g+p_b)
with the proper fixed spectral fractions and weak/bright ratio. Use one
phase setting across all wavelengths in a case. For each incident angular
ray with DFT amplitudes v_j, calculate total routed power sum |v_j|² |r_j|²
and matched desired ray power |sum |v_j|² r_j|² (similarly t). Average
over the incoherent rays. The second is deliberately stricter than plain
transmission, because redistributed power is not necessarily useful vision.
A weak-only pass is also tested, and hot output includes both sources.
The frozen phase treats the mean powers as the slow-envelope drive;
it enforces flux conservation but neglects instantaneous beating and
frequency conversion. It is a best-case mean-power response, not a
microscopic electronic Kerr constitutive derivation. No one-sided
isolation claimed; reciprocity at a frozen operating point is enforced,
and the dynamic reciprocity result for additional waves in Kerr systems
is relevant context, not a general no-go for intensity reflection.

For a quick instantaneous stochastic alternative, single circular Gaussian
mode mean intensity I gives exponential intensity x=I_inst/I and a phase
phi*x. The exact power-averaged rejected fraction is
(1-Re[(1-i phi)^-2])/2, peaks at 9/16 for phi=sqrt(3).
The first-order temporal field-correlated rejection fraction is
|(1-(1-i phi)^-2)/2|², peaks at 1/3, not total specular reflection.
For independent Gaussian glare and background in the same mode, the
conditional expectation of either field given their sum z is proportional
to z; each sees the same input-output field correlation and cannot get a
separate threshold. Numerical 200,000-sample demonstration compares energy
closure and this analytic prediction. This stochastic model is a single
narrow-band envelope, not a broadband FWM calculation.

## 3. Étendue, finite nonlinear strength and bandwidth

For air, area A, uniform circular source cone half-angle alpha,
projected solid angle Omega=pi sin²(alpha). Geometric radiance
conservation gives M ~ A Omega/lambda² transverse modes per polarization.
An incoherent Gaussian normal-incidence angular distribution of standard
deviation sigma in both directions has peak angular radiance I/(2 pi sigma²)
and the same phase-space scale: a diffraction-limited single spatial mode
per polarization receives at most min(I A/2,I lambda²/(4 pi sigma²)).
This is a radiance/mode-count resource diagnostic with paraxial assumptions,
not a hard wave-optical mode-volume theorem. The actual network distributes
the total aperture power itself, so do not apply this cap a second time.
Unpolarized illumination splits equally; no duplicated full-band power.

For a 50:50 splitter, phase of a single active Kerr arm is
phi=(2 pi/lambda) n2 S² L_eff P/(2 A_eff).
We grant A_eff=(550 nm/4)², overlap unity, path up to 1 m, slow-light
factor S up to 100 and n2=2.4e-19, 1e-16, 1e-12 m²/W.
The S² term is an optimistic nonlinear slow-wave scaling, not a
guarantee of bandwidth or achievable coupling. Loss alpha reduces L_eff
to (1-exp(-alpha L))/alpha, and transmission to exp(-alpha L).
Full rejection requires actual matched-R, not simply phase >=pi/2,
which is only a necessary first-threshold resource test. Very high
phase can actually spoil a periodic interferometer; the normalized
network phase is searched independently. n2=2.4e-19 is a documented
SiN-family reference, not measured over this visible band. Larger n2
cases are generous sensitivities, not lossless material candidates.

Delay/bandwidth consequence: for a first-order stable lossless all-pass
pole with center omega0 and width a>0, group delay
tau=2a/[(omega-omega0)^2+a²], integral over real omega 2 pi.
If excess delay across the visible band (B=c*(1/400nm-1/700nm)) is
synthesized exclusively by N such poles, N>=B*tau_excess with
tau_excess=n(S-1)L/c. This is topology-specific delay-order accounting,
not an all-device bound (literal long delay lines and Bloch bands are
different). Full-band slow light, loss, dispersion, and actual relay
volume must be validated instead of assuming arbitrary common enhancement.

## 4. Collective electromagnetic Maxwell-stress alternative

Without excitons or optically excited populations, grant all incident
power on area A to a collective displacement driven by radiation pressure.
For an isolated lossless mirror F=2 I A/c. Internal forces can exceed this
by recirculation or mechanical leverage (not the total external net force);
scan force enhancements 1,10,100,10000 as hypotheses, not physical results.
A moving reflecting arm requires displacement x=lambda_max/8 to create
pi/2 phase at 700 nm. k<=F/x. At 400 nm the weak-only displacement at
ratio .1 causes phase phi_w=4 pi*.1*x/400 nm. For a thermalized classical
harmonic coordinate at 85 C, phase variance
sigma_phi²=(4 pi/400 nm)² kBT/k. The weak transmission expectation is
(1+cos(phi_w) exp(-sigma_phi²/2))/2. Requiring >=.95 gives k>=k_thermal.
A critically damped mechanical coordinate has unsettled fraction
(1+omega*t) exp(-omega*t); 90% displacement at 10 ms implies
k>=m*(3.88972/.01)^2. Recovery is then <=100 ms. This is displacement
timing, not optical step settling. Evaluate overlap k_max>=max(k_thermal,
k_timing) for mass/area (1e-6,1e-4,1e-2 kg/m²) and patch area
1e-8..1 m². Such an ideal single-coordinate membrane must still sort angular
modes, preserve cold optical transmission, withstand mechanical noise and
environment and satisfy spatial footprint. Pooling a metre-square of
multimode illumination into one displacement does not establish angular
selectivity. A conditional internal force enhancement via one-mm-scale
recirculation is also translated into the excess delay pole-order budget;
other mechanisms may differ. No claim of absolute force limit inside a
structured medium or minimum mass of every mechanical design.

## Literature (scope, not proof of material realization)
- Doran & Wood (1988) nonlinear loop mirror, https://doi.org/10.1364/OL.13.000056.
  Waveguide nonlinear interferometry is established; V38 is an ideal two-path
  scattering map, not a copy of the NOLM geometry.
- Shi, Yu & Fan (2015), https://doi.org/10.1038/nphoton.2015.79.
  Simultaneous weak-wave reciprocity limits Kerr isolation, not all passive
  intensity-dependent reflection.
- https://home.physics.leidenuniv.nl/~exter/CQO/CQO.pdf, optics chapter,
  projected étendue and mode count per polarization.
- https://doi.org/10.1016/j.optcom.2018.03.048, analysis of Kerr enhancement
  in slow-light silicon nitride including bandwidth/loss constraints.
- https://iopscience.iop.org/article/10.1088/1468-6996/15/2/024602,
  slow-light Mach-Zehnder devices and delay-bandwidth constraints.
- https://pmc.ncbi.nlm.nih.gov/articles/PMC8052462/, SiN n2 reference
  2.4e-19 m²/W; not a visible broadband material characterization.
- https://pubmed.ncbi.nlm.nih.gov/19506657/, 532 nm nanocluster SiN film
  pulse measurement of nonlinear refraction and absorption; not an
  established lossless broadband n2.
- Aspelmeyer, Kippenberg & Marquardt, https://doi.org/10.1103/RevModPhys.86.1391,
  radiation-pressure coupling, mechanics and thermal noise.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest discover -s simulation -p 'test_v38_modal_architecture.py' -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python simulation/v38_modal_architecture.py --output results/v38.json
```

The new CI job depends on V37, pins NumPy 1.26.4/Python 3.11, as before,
and writes v380-modal-architecture. Local tests use Python 3.12/NumPy
2.3.5; the exact CI version combination is not locally verified.
No remote CI was run as part of this patch review. Negative scientific
results do not cause failing CI; mathematical invariant/unit test errors do.

## Local numerical findings

| Screen | Number | Conditional / necessary passes |
|---|---:|---:|
| Finite aperture arbitrary frozen effect | 216 | 71 |
| Two-path broadband modal router | 128 | 0 |
| Material-reference linked modal router | 128 | 0 |
| Single modal phase-resource sweep | 324 | 38 |
| Thermal/timing/force mechanical bounds | 60 | 8 |
| Qualified material/device | — | 0 |

All 54 same-direction equal-distribution discrimination cases fail.
At 0.1 degree separation 7/54 pass the relaxed optimum effect bound;
at .5 degrees 24/54; at 1 degree 40/54. The 145 failing cases are
identified by an upper bound below .50, not by failing to design a
particular router. Max computed primal-dual gap 3.54e-5 including
numerical trace correction; four selected pupil refinements change
upper values by at most 5.77e-5 (not a global quadrature error guarantee).
For 700 nm, 1 mm pupil, sigma=.1 deg, separation=.1 deg, incidence 60 deg,
fine bound .243692; even perfect frozen optics cannot meet 50%/95%
for those distributions. At 550 nm, 1 mm, .1 deg width, .5 deg separation,
74.5 deg incidence, fine bound .994529, so distinct modes can in
principle be separated in some geometries.

Router: 49 log phase grid points from .1–64, plus 65-point local refinement
on each near-threshold case. No candidate passes the strict matched-mode
test; best score 0.999109. Best case (100 um aperture, .02 deg sigma,
.5 deg separation, normal, zero bin offset, .001 background ratio, isolated
spectral channels, phase550=10.3978) gives worst 5-band total glare rejection
51.0068%, matched glare rejection 50.1999%, generic background throughput
97.4055%, matched background throughput 94.9154%, cold matched T 99.99985%.
Thus counting generic throughput alone hides a failure of the desired
image-mode gate: it misses 95% by only 0.0846 percentage points. A different
interferometric design might close that small optical gap; no claim of
impossibility on all continuous control settings or all angular spectra.
Maximum numerical port energy balance error across sampled best cases
5.56e-16. However, the same best normalized phase requires n2=2.065e-14
m²/W even granting 1 m interaction, x100 slow-light and zero loss;
~86,040 times the chosen 2.4e-19 reference. The actual reference-material
network screen across 128 cases achieves at best 1.4293e-6 matched glare
fraction (0.0001429%). This is analytically disjoint from the phase-only
near-miss. No model satisfies the full angular, thermal or spectral
qualification requirements.

The normalized isolated/pool comparisons share total spectral power;
they are ideal cases and do not demonstrate a physical channelizer.
The independent spectral route's full-power normalized phase is larger
because each band receives one fifth of power.

The single-spatial-mode resource screen (324): 0/108 at n2=2.4e-19;
2/108 at 1e-16; 36/108 at 1e-12. The reference's best phase is .004775 rad,
~329 times below pi/2 even with 1 m, S=100, zero loss, 1 mm square aperture,
.02 degree source width, per-polarization power 6.585 nW (radiance-limited).
n2 needed for that one mode's first half-power threshold >=7.895e-17.
If its excess 660.46 ns is supplied by all-pass poles over 400–700 nm
(B~321.2 THz), at least 212,142,858 first-order poles are needed in this
topology-specific model. This is not a claim that every slow-light design
needs this many discrete cavities; it demonstrates a resource assumption
requiring a real broadband delay mechanism.

Gaussian instantaneous single-mode check: theoretical max total rejected
power 56.25%, MC 56.2189%, exact same-mode first-order transmission
correlation .203125, sampled glare .203570 and background .190040
(weak-source estimator noisier), max energy error 6.22e-15.
The 1/3 maximum first-order correlated rejected fraction is not a cap on
total glare rejection since frequency/temporal reshaping can carry power.

Mechanical: 0/15 unenhanced force passes, 8/60 conditional overlaps with
assumed boosts 100 or 10,000. At 1 mm square, exceptionally light areal mass
1e-6 kg/m², F=2.224e-16 N, k_max=2.541e-9 N/m, k_thermal=3.637e-5 N/m,
k_timing=1.513e-7 N/m; deficit 14,311, 90% displacement time 77.16 ms
and averaged cold T=.5 at target k. Across all unenhanced cases minimum
deficit 59.53 (timing), independent of making area larger at fixed
areal mass. At 1 mm area even hypothetical force boost 10,000 remains
below thermal stiffness; the passing cases require >=1e-4 m².
For 100x/10000x recirculation enhancement in a 1 mm scale topology,
the corresponding excess delay pole-budget diagnostic yields 212,143/
21,426,429 poles respectively. Mechanical leverage or other force
mechanisms have separate mass/geometry/energy constraints. Passing
this necessary gate is not simultaneous optical exclusion or
qualification; pooling one coordinate across directions would generally
modulate background as well.

Next gate: investigate a **nonresonant phase-space-selective relay with
a genuinely measured nonlinear phase per unit radiance** or a separate
collective mechanical topology with jointly derived displacement, mode
sorting, reciprocal force enhancement and thermal response. First apply
the arbitrary-effect bound to measured headlamp/background angular
distributions and reject overlapping scenarios before optimizing hardware.
The near-miss with ideal phase does not rescue the nonlinear resource
gap. Do not change target, claim isolation, or raise n2/S independently
and call a material identified. No universal impossibility proof.
