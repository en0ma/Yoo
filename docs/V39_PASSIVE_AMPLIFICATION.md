# V39 — passive amplification under modal and thermodynamic constraints

Research diagnostic; **zero qualified architectures**. No changes to original
GlareShield specification. Base en0ma/Yoo PR #1, branch
`glareshield/simulation-ci`, commit `2daf6ad14831727f7e2f4285a25c69091b936ec8`.
CI 52052890171, artifact 17953576643, SHA-256
`494e3f7096f166350b544dc79d9689f404f5d22723165f4084a915a4de211120`.

## 1. Reproducibility and prior work

Artifact contains v38.json and v38.log (GS_V380). Connector confirms run
and artifact head SHA, PR head and successful first page of 30 job summaries.
The first-page job listing omits the V38 job ID; the artifact's numerical
execution log is available, not the complete infrastructure log. The four
changed source blob hashes match the pinned commit: workflow
3e8b8530da6529078e62fff73fdc46f19414d77d, V38 source
3a80f515930fb014c8735ed82678760652e35dd2, V38 tests
a445167f74c7ee0e6e3ce68f508ac180309e009a, V38 doc
0610daa7e4ab7031e46fedc99d6e770bb4a4d9b6.

Independent local rerun (Python 3, NumPy 2.3.5, SciPy 1.17.0; proposed
CI additionally pins NumPy 1.26.4/SciPy 1.12.0). 11,963 numeric leaves,
276 discrepancies at rtol=2e-7, atol=1e-13 (263 bound rows, 12 convergence
diagnostics, one aggregate), zero bool discrepancies, max absolute
3.16396581698e-7 at bounds[154].upper. The compressed dual bound's
near-null eigenvalues and square-root truncation correction are a
plausible sensitivity. At the worst differing row, an uncompressed
64-sample solve gives upper=.0710771158210782 and lower=.0710771158210778
(vs CI compressed lower=.07107711582107681), confirming that the
underlying discrimination value is stable for this row; not a proven
causal diagnosis for every discrepancy. All original gates
reproduced: 71/216 discrimination necessary passes, 0/128 routers,
38/324 phase resources and 8/60 mechanical necessary passes, 0 qualified.

Avoid repeat: V25–V26 already studied Kerr, channel packing and focusing;
V30–V35.1 studied orbital/population, collective, exchange and reservoir
mechanisms; V36 exchange overlap yielded 40 conditional controls, V37
microscopic linewidth, thermal and reciprocal capture eliminated
qualification. V38 added general frozen optical effect discrimination,
finite pupil DFT network, phase budget and radiation-pressure stiffness.
V39 extends rather than restarts these: phase-preserving differential
router, rank-one matched-pupil projection, finite-band probe, unitary
cascade, Kerr cavity cusp budget, coordinate-conserving lever, fixed-bias
two-state thermal switching, reversible quartic diffusion and recovery.

## 2. Unchanged requirements

Use historical 10 lux / 300 lm/W = 0.033333 W/m² example (not a universal
conversion), 400–700 nm, matched-mode glare reflection >=0.50, useful
background transmission >=0.95 in bright and weak-only conditions,
response <=10 ms, recovery <=100 ms, 253.15–358.15 K, 0–75 degrees and
both polarizations for ultimate device. No external pump, voltage,
feedback, power supply, permanently consumed preload, or population
reservoir. Need actual specular return, image quality, loss and haze on
glazing; all computations here are screens, with ideal relays.
Ratios .001 and .1 are tested, not a claim to cover all backgrounds.
Same angular/spectral/polarization mode is not distinguishable by source
label. For frozen optical response E=R†R with 0<=E<=I and background
density b>=eta*g, T_bg>=.95 implies eta*R_g<=.05; at R_g>=.5, eta<=.1.
A nonlinear same-mode device sees the combined field, not source tags.
No guard band is introduced into the product requirement.

## 3. Optical channelization

V38 DFT pupil weights, both simultaneous incoherent sources drive the same
phase map. Compare (1+exp(i phi))/2,(1-exp(i phi))/2 with symmetric
t=cos(phi/2), r=-i sin(phi/2), a unitary reciprocal two-port. Push-pull
removes the channel-dependent common phase but grants opposing nonlinear
phase shifts; no material realization asserted. Achromatic option
grants frequency-dependent nonlinear coefficient/length cancelling
1/lambda dispersion; not an adaptive controller. Isolated spectral bins
split incident power five ways; pooled cases are optimistic wavelength
registration. Phase is optimized by finite log grid and local bounded
refinement, not a proof of a global optimum. In a fixed device phase
coefficient cannot be retuned for incidence or background ratio.

At V38 nearest 100 um, .02 deg sigma, .5 deg separation, normal, zero
offset, ratio .001, isolated spectrum: ordinary optimized phase 10.3665,
R=.49965669,T=.94934772,cold T=.99999856; push-pull nondispersion-compensated
phase 10.48267 gives R=.50835477,T=.96587396,cold T=.99999859. Required
n2=2.0818e-14 m²/W for optimistic 1 m path, slow factor 100,
tiny (lambda/4)^2 area; ~86,742 times 2.4e-19 SiN benchmark.

128 focused DFT cases: 73 conditional passes, all at 0 degrees, 0
reference material passes. At 220 um,.02 deg,1 deg sep, normal, ratio
.001 push-pull, dispersive, phase 12.29658: R=.52517,T=.997823.
Best required n2 among DFT passes =4.99483e-15 m²/W (~20,812x reference).
The benchmark maximum matched R is 1.566e-9 across this focused set.

New fixed rank-one matched-pupil sorter: project onto normalized
plane-wave pupil u, P=|u><u|, transmit complement. Each plane-wave
input has overlap p=|<u|v>|²; R_matched=|r|² E[p²],
T_matched=E[|1+(t-1)p|²]. Rectangular pupil gives separable sinc²
overlaps; calculate first and second moments exactly under sampled Gaussian
angular quadrature. A fixed bank, waveguide relay, specular outcoupler,
wavelength registration and aperture tiling are not built. 288 cases
(60–160 um x 30/100 um, .5 deg separation, .02 deg sigma,
0/60/74.5 deg, 0/.02 deg misalignment, ratios .001/.1):
80 ideal passes (60 at normal, 20 at 60 degrees, none at 74.5).
Minimum n2 among passes 1.0733e-14; benchmark max R=3.338e-10.

Dense probe: each five-wavelength pass tested at 31 wavelengths, nearest
nominal bin's phase-setting power retained, probe does not create extra
incident power. This is optimistic within-bin registration of the ideal
sorter, not a true integrated broadband spectrum or robust angular design.
72/73 DFT and 75/80 rank-one retain gates; 147/153 combined. Of rank-one
dense passes 60 normal,15 at 60 degrees. No 74.5-degree pass. No matched
background at same mode is selectively preserved. These counts are model
cases, not independent physical candidates or simultaneous all-angle passes.

All 38 V38 phase-resource passes audited at their actual phase and
transmission, 16 combinations each (ratios, push-pull, achromatic,
pooling): **0/608** exact. Test fixed smaller overlap/path phase candidate
from matching V38/V39 searches without assuming extra gain; 7/38 rows
have conditional tuned pass, all n2=1e-12 m²/W (4.17 million times SiN),
100 um,.02 deg and slow factor 10 or 100. No measured material claim.
Two weaker n2=1e-16 rows remain rejected. Changing interaction length
while keeping original loss is conservative for ordinary propagation,
but slow-light bandwidth, geometry, actual opposite Kerr signs, loss and
dispersion are not demonstrated. The V38 resource phase reference assumed
full pooled per-mode power; isolated spectrum splits it, never re-applies
radiance cap inside the router.

### Passive cascade and optical nonlinear criticality

For U_total=product(U_j), with fixed static unitary elements,
||U_hot-U_cold|| <= sum ||U_j,hot-U_j,cold|| by telescoping and unitarity.
A transition from R<=.05 to R>=.5 requires a state-space angle of at least
asin(sqrt(.5))-asin(sqrt(.05))=0.5599 rad. For balanced differential
phase generators, sum |delta_phi| >= twice that angle. A cascade of 1,
4,16,64 aligned ideal stages with fixed total phase gives the same
sin²(phi/2) reflection; no phase-action gain from stage count alone.
A statistically mixed source is harder; the bound is not a general
restriction on an independently powered amplifier.

Driven Kerr cavity in optimistic single-mode normalization:
dx/dt from complex amplitude a, da/dtau=-(1+i delta)a+i|a|²a+sqrt(y),
tau=kappa*t/2; steady x=|a|² satisfies y=x[1+(delta-x)^2].
x=2g_U U/kappa, y=8g_U P/kappa² (critical upper external coupling),
g_U=omega*n2*c/(n² V), cusp at delta=sqrt(3), y=8/(3sqrt(3)).
Linearized max-real eigenvalue in units kappa/2 is
-1+Re sqrt(x²-(delta-2x)²), approaching zero near fold (critical slowing).
Use V=(lambda/2n)^3=2.60e-21 m³, n=2, incident per polarization mode
6.585 nW (Gaussian étendue cap at .02 deg), ideal one-port zero intrinsic
loss. Visible frequency width 321 THz, one linewidth covering band
Q~1.70: SiN cusp threshold 33.1 kW, deficit 5.02e12. Single-mode CMT
itself unreliable at such Q, so order of magnitude is only a diagnostic.
For N equal spectral bins, kappa=2pi*bandwidth/N, P_bin=P/N, threshold
ratio scales 1/N under these assumptions. 21 checks, 2 ideal cusp-budget
passes only at n2=1e-12 and N=1e8,1e10 (Q=1.70e8,1.70e10).
Even N=1e10 leaves SiN deficit 502x. A one-port cavity's frozen
reflection magnitude is unity; phase readout/remapping, incoherent
illumination, loss, tolerances, mode packing, independent resonator
couplings and automatic reset must be solved separately. A cusp budget
is not an actual bistable operating point or switching qualification.

## 4. Mechanical leverage: no free generalized work

Let input displacement q, output x=g*q. Virtual work F_q dq=F_x dx
requires F_x=F_q/g. Input mass m and stiffness k transform to m/g² and
k/g² in output coordinate. At thermal equilibrium var(q)=kBT/k,
so var(x)=g²*kBT/k. In harmonic model with fixed k, force F=2P G/c and
readout phase slope 4pi*g*G_read/lambda, choose q=700 nm/(8g G_read),
k=F/q. Cold drive .1F, hot 1.1F. Evaluate exact Gaussian mean
R=(1-cos(phi_mean)*exp(-var_phi/2))/2 at wavelengths and critical
damping step residual (1+omega*t)exp(-omega*t). Test R at 10 ms,
T at 100 ms, cold T, equilibrium hot R, and displacement t90.
A perfectly independent hot useful-background channel is granted;
the mechanical model alone does not implement one.

All eight V38 mechanical passes expanded: 480 cases (five lever ratios
.01,.1,1,10,100, readout gains 1 or same value as force gain, three
temperatures, full aperture or one-mode cap). 135 necessary passes
(45 fixed cases at all three sampled temperatures), all use total
aperture optical power 100x/10000x internal force. 0/240 one-mode-power
cases pass. Large-area collective absorption or force may sum incoherent
modes, so the single-mode cap is a deliberate architectural assumption,
not universal. The separate full-aperture branch then owes an explicit
angular sorting and reciprocal force/readout architecture; no independent
gains granted as physically implementable. The V38 1mm internal
circulation order stays millions or greater at large enhancement
if realized by all-pass recirculation over visible band.

For an adiabatic lossless scalar scattering eigenphase Phi(q), photon
flux P/(hbar omega) and conjugate momentum hbar*dPhi/dq imply
F=(P/omega)dPhi/dq, hence work W=P*deltaPhi/omega. In a multiport system
the generalized operator is -i S† dS/dq; force is input-state expectation,
not arbitrary gain. Equal-arm drive may cancel forces. For shared drive
and readout phase, independently multiplying force and transduction
overcounts. At 358 K, a pi phase with full 1 mm² aperture gives
W/kBT=.006184; 1 cm² would give .6184; 4.762 cm² required for ln19 even
before sorting. With 6.585 nW mode cap, W/kBT=.001222 (at 550 nm), 2410x
below ln19. Full optical power granted to phase drive is generous.
Separate drive/readout paths can evade this specific scalar identity
but must exhibit independent energy/étendue budgets.

## 5. Reversible thermally activated buckling

Binary idealization: transparent/reflecting state energies differ by
optical work W=F*dx. Detailed balance p/(1-p)=exp(-deltaE/kBT),
so from <=.05 reflective probability cold to >=.5 hot requires a change
of at least ln(19)=2.94444 kBT; .05 to .95 requires 2ln19. More generally
for a fixed pair of state basins and bounded conservative work the log
odds change cannot exceed the range of that work in kBT: both partition
sums change by weighted means of exp(-deltaU/kBT). Prestrain cannot
supply sustained work on repeated closed cycles without recharge.

Set fixed preload to cold p=.04 at hottest temperature, lower at colder
T, leaving finite recovery margin below .05. Optical mirror phase at 700 nm 2pi/(1+700/400) gives equal-ripple
minimum reflectivity .82743 in the full first lobe; hot occupancy must
exceed .60428, not merely .5. Symmetric saddle barrier B with fixed
energy, curvature-based attempt rate sqrt(32 Ebarrier/(m dx²))/(2pi),
forward/reverse rates nu exp(-B ± logodds/2). If one barrier is negative,
shift both by the same amount to preserve detailed balance and cap rates.
This is a phenomenological optimistic two-state model; shallow or tilted
barriers, actual Kramers prefactors, inertial turnover, deterministic
snap-through and fatigue are not derived by this approximation.
Step solution p(t)=p_eq+(p0-p_eq)exp[-(k_++k_-)t], t90=ln10/(sum rates).
Optical hot at 10 ms must reach R>=.5, and cold occupancy after
100 ms must be <=.05 (sufficient for T>=.95 throughout this ideal
first-lobe mirror). Relative t90 gates also applied. No active reset, no externally replenished
preload.

1,440 cases (eight previous passes x lever .1/1/10 x readout 1/G x
five barriers 1/3/6/10/20 kBT298 x three temperatures x full or mode cap):
137 ideal passes (43 fixed configurations at all 3 temperatures), all
full aperture. 0/720 one-mode cases. Some mode-cap cases have sufficient
static bias only by assuming huge independent internal force gain and
lever motion, but barrier/mass/response prevent a joint pass. A real
multi-mode force actuator would require independent optical collection,
rejection and thermal feedback proof.

## 6. Critical softening and Langevin diffusion

For U(y)=a*y²/2+b*y⁴/4-h*y in kBT, dynamics overdamped
dy=-U'(y)d(t/t0)+sqrt(2)dW, t0=gamma*q0²/kBT. Fixed b>0 regularizes
the susceptibility. Covariance identity d<y>/dh=var(y): increased
static susceptibility simultaneously increases thermal fluctuations.
Discretize on reflecting grid with Scharfetter-Gummel neighboring rates
B(z)=z/expm1(z)/dy², preserving discrete detailed balance exactly.
Similarity transform gives symmetric tridiagonal generator; gap controls
asymptotic relaxation, not necessarily observable switching time.
Use explicit damping gamma=20 sqrt(m*kBT/q0²), reference mass 1e-12 kg,
q0=87.5 nm. Strong-friction approximation may fail at high local curvature.
Grid convergence tested at 301/601 nodes. Flag spectral gaps below
100 machine eps times largest diagonal as unresolved, rather than
pretending a numerical zero gives known infinite recovery.

126 tests, 0 satisfy simultaneous cold T and hot R even granting
perfectly separate background and calibration of cold mean. At 358 K,
b=1, unenhanced 1 mm², dimensionless a=8,2,0,-2,-8: cold variance
.1198,.3451,.6760,1.6655,7.8682; gap90 .00687,.02008,.04188,.1531,
~144865 s. Largest resolved cold gap time ~172309 s; 9 cold and 6 hot
gaps unresolved. Eight explicit master-equation on/off steps (10 ms
pulse, recovery to 1 s) compute spectral expansion, normalization error
<1e-9 and probability errors <1e-12. Softening improves response
susceptibility while thermal phase noise spoils transparency and
critical slowing makes reset difficult.

## 7. Literature and limitations

- Aspelmeyer, Kippenberg & Marquardt, *Cavity optomechanics*, Rev. Mod.
  Phys. 86, 1391 (2014), https://doi.org/10.1103/RevModPhys.86.1391.
  Optical backaction, thermal motion and nonlinear dynamics.
- *Observation of optomechanical buckling transitions*, Nat. Commun.
  8, 14481 (2017), https://doi.org/10.1038/ncomms14481.
  Demonstrates a high-finesse pumped device; 2.2 mW each pump in the
  cited second-order transition, not broadband passive 10-lux operation.
- Hänggi, Talkner & Borkovec, *Reaction-rate theory: fifty years after
  Kramers*, Rev. Mod. Phys. 62, 251 (1990), https://doi.org/10.1103/RevModPhys.62.251.
  Thermal activation and limits of barrier-rate approximations.
- Ambichl et al., *Focusing inside disordered media with the generalized
  Wigner-Smith operator*, Phys. Rev. Lett. 119, 033903 (2017),
  https://doi.org/10.1103/PhysRevLett.119.033903. Scattering parameter
  derivatives; force conjugacy is used here for an ideal scalar channel.
- *High-yield, wafer-scale fabrication of ultralow-loss, dispersion-engineered
  silicon nitride photonic circuits*, Nat. Commun. 12, 2232 (2021),
  https://doi.org/10.1038/s41467-021-21973-z. SiN n2=2.4e-19 m²/W
  benchmark, not an asserted constant over visible or high slow factor.

No RCWA/FDTD device, physical layout, material dispersion/loss tensor,
TE/TM response, image relay, coherent/unpolarized multi-source averaging,
continuous temperature tolerance, shock/vibration or glazing integration
qualified. No no-go theorem for all passive nonlinear matter; model
constraints are explicit. A genuine next step is a physically specified
opposite-phase (or common-phase compensated) low-loss mechanism with
measured visible nonlinear response; experimentally measurable angle and
wavelength bank crosstalk; or independent multimode mechanical force
collection without destroying useful modes. Do not promote conditional
passes as material candidates without those resources.

## Reproduce

```sh
pip install numpy==1.26.4 scipy==1.12.0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest discover -s simulation -p 'test_v39_passive_amplification.py' -v
python simulation/v39_passive_amplification.py --v38 v38.json --output results/v39.json
```

Local full optics and mechanical run, then final fixed-preload binary
recalculation using saved identical optical checkpoint; clean rerun and
final artifact agree exactly in every section except the intended binary
changes and its aggregate. 39 local V36–V39 tests passed (13 V39).
Proposed CI executes without checkpoint. CI environment versions were not
locally matched; remote execution only after approval.

CI job downloads the V38 result from the same run and uploads
`v390-passive-amplification`. All previous jobs and requirements retained.
