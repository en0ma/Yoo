# V37: microscopic consistency of the V36 conditional survivors

Pinned input: en0ma/Yoo PR #1, commit 27392eb8a29dbe9ed75df77d7c54fc84ad0e1773,
run 52024538549, artifact v360-reservoir-feasibility (17941902111).
ZIP SHA-256: 0787da41029c5d3a062b1fcb23bc0326a23cca92b6e5c1b7e4ddf5721b39588b.
Inverse input artifact 17941971634; microscopic input 17941597111.
Research diagnostics, not optical or material qualification.

## Cohort and provenance

All 40 width_0.01x conditional exchange-overlap IDs are checked against their
original V35 parameters and exact V36 control windows. 240 samples per candidate
(3 temperatures 253.15–358.15 K, 5 wavelengths 400–700 nm, 16 incidence angles
0–75 degrees). All share offset 1 eV, index 3, coupling 0.1 eV, detuning 1 eV,
bare exciton mass 0.01 m_e, Q=1e12, absorption 0.02, narrowed bare linewidth
0.1 micro-eV. Only thermal slope, bare lifetime (0.1/10 ms), deformation potential
(0.01/0.1 eV), and precursor transfer/loss rates vary. These are not 40
distinct material architectures.

All maximum exchange values are 4.5719785e-4 eV um^2, from reduced mass
0.001 m_e, dielectric=1, factor=12, radius 26.46 nm, binding 54.42 meV.
116 candidate/allowed-exchange tuples (four unique microscopic parameter
sets) are evaluated, not merely the maximum interaction. Exchange factor and
dielectric screening are ideal hydrogenic assumptions rather than a measured
material. Required U spans 1.12783e-4–2.48754e-4 eV um^2; upper bounds
0.00488444–0.0106741. The range is an optimized five-way fixed power allocation,
not actual simultaneous incoherent optical scattering.

## Physical model and bounds

### Linewidth, oscillator poles and population lifetime

For photon and exciton energy widths gc=Ec/Q and gx>=hbar/tx, the passive
complex oscillator matrix has diagonal Ec-i gc/2, Ex-i gx/2 and off-diagonal
g. Its eigenvalues give exact poles for this two-mode Markov model. The V36
weak-loss Hopfield width (1-X)gc+X gx differs from the exact lower pole by
less than 2e-14 relative in the control cohort; V37 retains that approximation
for comparability, also reporting disagreement in each scenario. A bare
measured homogeneous FWHM already includes population decay; use max(gx,
hbar/tx), not their sum. Acoustic scattering and backward transfer in the
V36 effective polariton model contribute hbar*(rate+kback). Measured linewidth
benchmarks are separate sensitivity cases, not additive bounds or the same
material as the hypothetical candidate. In particular, microscopic scattering
channels could overlap with measured linewidth; no material inference is made
by stacking the benchmarks.

Population loss gamma=(1-X)Ec/(hbar Q)+X/tx; the same Q enters the photon
linewidth and population decay. In the separate capture model, tau=1/
[gamma+kback*kc/(kf+kc)]. The population step response uses both eigenrates
of the positive two-state rate system. For each candidate we invert the
maximum bare FWHM with bisection (fixed other inputs), and scan Q=1e8..1e14
at 121 logarithmic points to capture both low-Q resource loss and large-Q
timing/stability failure. Q endpoints are sampled, not exact boundaries.
No Q is assumed to be fabricable.

Control X spans about 0.00960–0.02225; maximum tau spans 0.504–0.530 ms.
Inferred maximum bare FWHM 0.184–0.406 micro-eV; required Q lower endpoints
2.51e11–5.62e11 and upper endpoints 3.55e12–1.41e13. At Ec~1.25 eV,
Q=1e12 corresponds to a photon energy lifetime of about 0.53 ms and
1.25 peV linewidth. A half-wave cavity round-trip loss of order 2*pi/Q
would be ~6.3e-12; this is an illustrative cavity model, not a universal
geometric bound. Coupling 0.1 eV is still an assumed oscillator strength,
not a measured overlap; a real design must solve Maxwell eigenmodes and
the oscillator strength, radiation, nonradiative and outcoupling losses together.

### Microscopic binding and entropy

Positive bare electron and hole masses imply mu/M<=1/4. The 0.01 m_e total
mass requires mu<=0.0025 m_e. Magneto-optical WSe2 measurements report
mu=0.20+/-0.01 m_e, implying M>=0.8 m_e at the nominal value, not a universal
semiconductor bound. Recompute dispersion and exchange using M=.8, mu=.2,
eps=4, factor=12 (idealized not actual WSe2 Keldysh screening): U=2.286e-6
eV um^2; best required U~1.128e-4, zero overlaps. D=1 eV sensitivity also
eliminates the retention gate in all 40. Electron and hole deformation
potentials are not identical to exciton deformation potentials; do not use
individual band values as universal exciton bounds.

For a **different**, thermalized, nondegenerate 2D e-h pair reservoir,
unit degeneracies, mass action gives n_e n_h/n_X = K =
(mu kBT/(2 pi hbar^2)) exp(-Eb/kBT), in inverse area. With n_e=n_h and
total pair density N, bound fraction = (N/K)*[2/(1+sqrt(1+4N/K))]^2.
At 358.15 K, even using each candidate's maximum full-power population
density (0.592–1.244 um^-2) as an optimistic total pair density, fraction
ranges 2.12–30.6% for the 116 tuples; 4.85–9.27% for maximum-U tuples.
Multiplying the full-power interaction budget by this optimistic fraction
leaves zero necessary overlaps. This is a conditional equilibrium-pair
architecture exclusion, not a bound on a driven lower polariton. Actual
continuum ionization rates, chemical potentials and optical populations
must be derived; do not apply Saha unconditionally to the V36 polariton.

### Reciprocal capture

Write dC/dt=S-(kf+kc)C+kb R and dR/dt=kf C-(gamma+kb)R.
Detailed balance for aggregate capture/reservoir manifolds gives
kb=kf*(gC/gR)*exp[-(Eincident-Er)/(kBT)]. The V36 equal-degeneracy
assumption is gC/gR=1, not a measured state count. Sweep ratios 10, 1000,
1e6 and 1e12 holding other rates fixed. Both reservoir density loss and
homogeneous broadening are recomputed. The energy drop is 0.405–1.855 eV;
the model assumes transfer over that gap with momentum preserved and up
to 1e12 s^-1 forward rate. A single low-energy phonon cannot bridge this
gap; cascade, DOS, selection rules and heat/energy conservation must be
explicitly modeled. Degeneracy sweeps are sensitivity tests, not measured
DOS or a forward capture calculation.

Single-pole alternative: an isolated passive one-port resonance of total
width Gamma has maximum absorptance at detuning dE of
A<=Gamma^2/(Gamma^2+4*dE^2), achieved at critical coupling in this model.
Allow every absorbed photon to produce one reservoir particle directly (no
precursor, no back-transfer or extra capture loss); bound density by
incident flux times A times 1/gamma. Include effective acoustic width in
Gamma optimistically. Even this generous direct alternative gives max A
2.45e-18, versus assumed 0.02. This excludes the isolated narrow-pole
capture route at the sampled detunings, not an independent broadband
absorber, Fano interference with absorbing background or multimode device.
A separate reciprocal feeding structure is required if pursuing this
architecture; its absorption, spectral packing, coherence and photon
yield remain unspecified.

### Nonlocal interaction: retain dynamics and thermal noise

V32.7's scalar density-density interaction gives for distinct coherent
plane waves cross/self=|1+V(q)/V(0)|. A nonnegative Fourier kernel with
V(0)>0 cannot beat 1 (incoherent density mixing is a different model).
Exchange or aligned dipole Hartree alone does not implement the required
negative Fourier sector; therefore none qualifies based on exchange alone.

Re-use the V33.2 static compensated Gaussian (L=158.717 um, l=.025 um,
c=.51), not a novel static kernel. New: supply attraction via a passive
relaxational mediator, V(q,w)/U=exp[-L^2 q^2/2]-
c exp[-l^2 q^2/2]/(1-i w tau_m), assuming exp(-i w t).
The static angular interval is q=2*pi*sin(angle)/lambda with extrema
0.1–75 deg and 400–700 nm. 20,001 log-q samples, not an analytic all-q
guarantee. Use complex cross/self for modulation frequency 100 Hz
(illustrative, distinct from population rise target). Static worst
0.051928, 100-Hz worst at tau_m=1 us 0.051945, at 100 us 0.142594,
at 1 ms 0.825010. Threshold 0.062467 at tau_m about 25.95 us in this
sampled model. No retarded Bogoliubov or full open-system stability proof;
keep V36's static kinetic cap as a screen only.

A classical equilibrium mediator coordinate z per coherent patch has free
energy A*z^2/(2G)+z*N, with attractive interaction G=c X^2 U, A=pi L^2.
Eliminating z gives -G N^2/(2A), and equipartition yields energy-shift
variance sigma^2=kBT G/A. Use the same relaxation time for exponential
thermal autocorrelation, and Gaussian cumulant coherence
exp[-Gamma*t/(2 hbar)-(sigma*tau_m/hbar)^2*(t/tau_m-1+exp(-t/tau_m))].
Solve T2 at coherence=exp(-1) and use 2 hbar/T2 as an equivalent coherence
width, not an exact FWHM for non-Lorentzian noise. This is a single
classical coordinate with a deliberately large averaging area;
full spatial fluctuation spectrum, non-Gaussian noise, quantum baths,
mediator propagation and correlated repulsive channel not modeled.
The best-U sigma maxima ~0.206–0.209 micro-eV. A 1 ps mediator can be
motionally narrowed; 1 ns fails despite passing dynamic angular threshold.
This links the assumed attraction to noise rather than allowing a noiseless
phenomenological compensator. It does not establish a physical 1 ps
mediator capable of the assumed coupling or long-range repulsion.

## Numerical results (conditional resource windows, not material passes)

| Scenario | Candidate overlaps /40 | Exchange tuples /116 | Minimum required U (eV um^2, max U test) |
|---|---:|---:|---:|
| control | 40 | 116 | 0.000112783 |
| narrow_1ueV | 0 | 0 | 0.00112585 |
| ws2_7meV | 0 | 0 | 7.87681 |
| trapped_polariton_1.2meV | 0 | 0 | 139.069 |
| lifetime_1us | 0 | 0 | 0.000692738 |
| D_1eV | 0 | 0 | 0.000115883 |
| Q_1e10 | 0 | 0 | 0.0126982 |
| Q_1e8 | 0 | 0 | 15.5162 |
| degeneracy_10 | 32 | 60 | 0.00011279 |
| degeneracy_1000 | 16 | 40 | 0.000154515 |
| degeneracy_1e6 | 0 | 0 | 0.0295659 |
| degeneracy_1e12 | 0 | 0 | 1.49402e+10 |
| same_pole_capture | 0 | 0 | 1.66551e+13 |
| mediator_1ps | 40 | 114 | 0.000115805 |
| mediator_1ns | 0 | 0 | 0.00342898 |
| mediator_1us | 0 | 0 | 0.0152062 |
| mediator_1ms | 0 | 0 | 0.0152315 |
| fast_mediator_deg10 | 32 | 58 | 0.000115812 |
| fast_mediator_deg1000 | 16 | 40 | 0.000158066 |
| optimistic_combined | 0 | 0 | 0.394513 |

Mass benchmark 0/40. Alternate thermal pair equilibrium necessary screen
0/40, 0/116. Combined favorable 1 ps mediator with gC/gR=10 gives 32/40
and 58/116, but all original speculative optical parameters remain.
Combined sensitivity 1 micro-eV, Q=1e10, tx=1 us and gC/gR=1e6: zero.
Actual qualified material candidates: zero. This is not a theorem excluding
all architectures, materials or other optical mechanisms.

## Literature context

- Moody et al., Nature Communications 6, 8315 (2015), DOI
  https://doi.org/10.1038/ncomms9315: coherent 2D spectroscopy separates
  population relaxation and pure dephasing; WSe2 residual HWHM ~1.6 meV
  extrapolated to zero density/temperature, not a universal linewidth floor.
- Selig et al., Nature Communications 7, 13279 (2016),
  https://arxiv.org/abs/1605.03359: microscopic phonon intra/intervalley
  scattering into dark states determines important decoherence pathways.
- Room-temperature observation of near-intrinsic exciton linewidth in
  monolayer WS2 (2022), https://pmc.ncbi.nlm.nih.gov/articles/PMC9012685/:
  intrinsic A-exciton linewidth around 7 meV; use as benchmark, not a claim
  that every material has this width.
- Wurdack et al., Nature Communications (2021),
  https://pmc.ncbi.nlm.nih.gov/articles/PMC8433169/: room-temperature
  free/trapped WS2 polariton widths 5.2/1.2 meV even with motional narrowing.
- Stier et al., https://arxiv.org/abs/1709.00123: WSe2 reduced mass 0.20+/-0.01
  electron masses; non-hydrogenic screened interactions.
- Rivera et al., https://doi.org/10.1038/ncomms7242: interlayer exciton
  lifetime ~1.8 ns; https://doi.org/10.1038/s41377-021-00500-1 reviews
  longer populations including microsecond dark reservoirs; they do not
  demonstrate optical coherence for those population lifetimes.
- Tan et al., https://pmc.ncbi.nlm.nih.gov/articles/PMC8302131/: reduced
  electron-hole overlap weakens oscillator strength; certain hundred-ns
  lifetimes measured at 4.3 K, not 85 C.
- https://link.aps.org/accepted/10.1103/PhysRevB.101.115307: fitted electron
  and hole acoustic deformation potentials in monolayers of order eV;
  not a universal excitonic differential deformation potential.
- Fan, Suh, Joannopoulos, JOSA A 20, 569 (2003),
  https://pubmed.ncbi.nlm.nih.gov/12630843/: passive reciprocal temporal
  coupled-mode constraints.
- https://doi.org/10.1002/adfm.202300363: 2D mass action model for
  exciton/free carrier fractions in metal-halide perovskites.
- Tokmakoff, Gaussian-Stochastic Model for Spectral Diffusion,
  https://chem.libretexts.org/Bookshelves/Physical_and_Theoretical_Chemistry_Textbook_Maps/Time-Dependent_Quantum_Mechanics_and_Spectroscopy_2025e_%28Tokmakoff%29/17%3A_Fluctuations_and_Dephasing/17.02%3A_Gaussian-Stochastic_Model_for_Spectral_Diffusion:
  Gaussian exponential-correlated thermal noise and motional narrowing.

## Reproduce and limitations

```sh
python -m unittest discover -s simulation -p 'test_v37_material_consistency.py' -v
python simulation/v37_material_consistency.py --inverse inverse.json --v36 v36.json --output results/v37.json
```

The appended CI job downloads V36 and V35.0 outputs from its own run.
The code rejects a missing or altered cohort/count, reconstructs each
control and exchange tuple and writes all candidate IDs including variant
flags, diagnostics, inverse thresholds and scenario results. It exits
successfully on a scientific negative result. No workflow rerun was
triggered for this local patch. Local Python 3.12/NumPy 2.3.5; CI pins Python
3.11/NumPy 1.26.4 as V36 did (not locally reproduced in those exact versions).
The model retains V36's five spectral points, imposed power allocation,
elastic scattering and scalar coherence assumptions; no measured broadband
capture oscillator strengths, ab initio band/phonon structure, full spatial
thermal noise, dynamic stability or passive nonlinear Maxwell scattering.
Do not equate an overlap or failure of this model with vehicle glass
qualification or fundamental impossibility.

Next research gate: a different optical architecture must demonstrate a
physical broadband capture pathway with independently measured oscillator
strength and momentum transfer, plus a short-correlation-time compensating
interaction with its spatial noise and stability computed. If no common
material parameter set meets the inverse targets, stop optimizing this
particular 0.01 m_e/high-Q polariton branch and investigate physically
distinct modal-selective mechanisms, with all simultaneous background
channels modeled.
