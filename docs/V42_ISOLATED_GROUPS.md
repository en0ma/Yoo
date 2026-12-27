# V42 — corrected photon momentum and isolated mechanical groups

## Provenance and mandatory erratum

Verified PR #1 head 8b7047f84f70b01102c375e4a8b3335e6cbd8bd3,
CI 52154098154, artifact 17993947615 (v410-localized-distributed),
ZIP SHA256 e581fab8a70e234ac75d0ece917971d5ae9b0ad26a5aa6562d6fbfcaab8edc75.
CI was successful; archived JSON and the saved local V41 JSON compared:
603,819 numeric leaves, zero outside rtol 2e-7/atol 1e-13, zero Boolean
differences. Maximum absolute difference 1.11759e-8 (not a normalized error).
Reproducibility does NOT establish physical correctness.

V41 source bug: in force(), g initially meant pupil overlap, then was
overwritten with per-ray accumulated mirror reflections. The subsequent
formula multiplied by the gain again, corrupting bright and weak forces.
V42 patch fixes V41 in place and adds a momentum-bound regression to
V41's test job, while preserving the archived report as historical with
an erratum. No claim of 1,442 physically valid uniform passes survives.

For pupil G(lambda), overlapping background B(lambda), tap f, irradiance
I, projected tile area A cos(theta), per-ray return s=R_clip(1-l), the
physical encounter sum is V_n=(1-s^n)/(1-s). The generalized force is
2*f*I*A*cos(theta)/c * mean_lambda[(G+ratio*B) *
E_ray[(R_clip+A_clip/2)*V_n*cos(theta_ray)]]. The weak force uses
0.1*G in place of G. No gain squared, no newly sourced photons.
With no absorption and perfect mirror, F <= 2 f I A cos(theta)*n*(1+ratio)/c.
The new regression checks the exact force and weak/bright ratio at
n=1,100,10000 and pure absorption gives one momentum transfer.

Original best V41 F=4.97932e-13 N/site; corrected F=7.65569e-17 N/site,
overstatement 6504.08x. After nominal spring retuning t90 147.173 ms
instead of 1.82488 ms. All 1,442 archived passing distributed cases
were individually reevaluated (both fixed old k and retuned k).
Force overstatement spans 84.64–6504.08x; fastest retuned t90=12.544 ms.
0 fixed-k passes, 0 retuned passes (best retuned score 0.79718).
The corrected full V41 re-sweep retains 7/3360 local timing-only passes,
0 local passes, 80/156 targeted distributed timing-only passes but zero
realistic distributed passes, 7/252 hypothetical perfect-reflector passes
(39 formerly), 0/54 material stress passes, 0/12 realistic angle trials
and 2/12 hypothetical angle trials. The distributed candidate count
changes because the corrected timing screen chooses a smaller set.
No V41 qualification. The correction is explicit; original CI artifact
remains immutable.

## V42 constraints and model

Original goals retained: passive no external pump/feedback, intensity
10 lux (300 lm/W illustrative, 0.033333 W/m²), glare matched reflectance
>=50%, simultaneous background and weak matched transmission >=95%,
10 ms rise / 100 ms recovery; 400–700 nm; 253.15–358.15 K; full 0–75°
both polarizations ultimately. The diagnostic uses nominal normal incidence
160x30 µm pupils, same V40 angular model, 0.02° spread, 0.5° separation,
background and weak glare 0.1 bright. V41 ideal relay, plane-wave coating
proxy, reciprocal balanced selected-mode readout and no mean readout
force are retained. Not full angular qualification or Maxwell FEM.

Consider one isolated n x n group, uniform ground stiffness k per site,
nearest-neighbor coupling kc, local critically damped mass m. A graph
Laplacian L has a zero uniform eigenmode, so K=kI+kc*L and equipartition
Sigma=kBT K^-1 yield var(q_i) >= kBT/(n²*k), irrespective of coupling.
Uniform-mode response t90=3.88972 sqrt(m/k), independent of kc. More
coupling cannot rescue force/mass timing or reduce the isolated group
uniform-mode thermal variance below this floor. For two groups connected
by finite springs, replace n² by 2n² for the full system uniform mode;
this weaker floor does NOT establish angular/spatial independence.
Any additional higher modes only increase local variance.

At fixed phase phi700, q=phi700*700nm/(4pi H), k=Fhot/q and
qcold=Fcold/k. At weak cold mean with cos(slope*qcold)>0, exact local
Gaussian matched transmission decreases monotonically with variance
because both mean t and mean t² decrease and B2<=B. Solve weak T>=.95
for variance ceiling vlim (all 31 wavelengths). Then isolated group
requires N>=ceil(kBT/(k*vlim)). If weak noiseless T fails, no finite
isolated group passes that condition. This is a necessary condition
within the harmonic/equilibrium/local-pupil model, not a global no-go.
The separate noiseless R10>=.5 screen is a design-selection heuristic;
it is NOT a necessary bound in all cases because thermal fluctuations
can raise mean reflectance for small phases. Noisy exact local power
tests then apply.

V42 scan: 280 V41 material mirrors, f=.005/.012/.02/.03,
100/10000 drive encounters, H=1/10/30/100, phi700=1.65/1.8/1.95,
nominal other path loss 1e-4. All spring values calibrated at nominal
intensity per design. 26,880 combinations. Timing screen excludes
link mass (optimistic). Survivors have exact weak variance ceiling and
noiseless R10 logged. Seven selected by smallest rigid group floor and
best distinct H among those passing noiseless rise screen.

Two side x side groups along x, free boundaries, nearest-neighbor axial
springs within the group, weaker ke=edge_ratio*k per boundary site
between adjacent groups. Two intra-group link masses per site plus
conservative uniform ballast for the cross spring. Exact separable
covariance from x eigenvectors and y cosine eigenvectors. Thermal variance
includes all internal modes. Deterministic half-plane forcing is uniform
in y, so exact x modal step response with local b=2 sqrt(km) applies;
zero modes critically damped, higher modes underdamped. Test aligned
boundary (entire first group hot) and straddled boundary (half first group
hot, other sites cold); steady, 10 ms rise, 100 ms recovery and 9 samples
per transition for useful background including ringing. Local exact
Gaussian power expectations at every modeled site/wavelength, not proof
of globally phase-registered output or continuous-time guarantees.
Sizes 2,8,16,32, link areas 1e-18/1e-16 m², boundary ke/k=0,.01,.1.
No gain of global group energy without summing the actual incident
power of distinct pupils, no incoherent mode funneling.

Independent angular coupling is not equivalent to a spatial edge.
Two coordinates coupled by kcross with hot and weak forces, evaluated
with ideal perfect-overlap noiseless ports, as in V41. A real axial
bridge with kcross/k near .01 would require tiny cross sections
(e.g. ~1e-24 m²). To examine a possible workaround, V42 models a slender
clamped-guided lateral flexural bridge with k_b=12EI/L³=E*w*t³/L³ and
mass rho*w*t*L. Residual tensile stress contribution sigma*w*t/L is
a leading geometric stiffness sensitivity, not an exact beam eigenvalue
solution. 81 combinations: L=30/69.28/160 µm, w=50/100/500 nm,
t=20/50/100 nm, tensile stress 0/1kPa/1MPa. Charges bridge mass to
one coordinate; ideal kinematic orientation and no additional anchors.

## Results

| Quantity | Result |
|---|---:|
| Original archived passes independently re-evaluated | 1,442 |
| Retuned or original-stiffness survivors | 0 |
| V42 combinations screened | 26,880 |
| Timing screen survivors | 798 |
| Weak necessary screen survivors | 347 |
| Also noiseless rise screen survivors | 189 |
| Exact finite group trials | 336 |
| Aligned passes | 0/168 |
| Straddled passes | 0/168 |
| Flexural bridge perfect-overlap noiseless passes | 0/81 |
| Fully qualified | 0 |

Minimum isolated rigid group size across 347 timing + weak necessary
survivors = 1,159,374 sites, side >=1077. This member has noiseless
R10=44.93%, so it is not a pass. Among 189 members also meeting the
noiseless rise screen, minimum floor = 1,888,197 sites, side >=1375.
The latter candidate: titania/silica chirped 24 pairs, radius 1.2 µm,
NA .5, tap .02, H=10, 10,000 drive encounters, phi700=1.8;
effective encounters 3730.55, Fhot=7.69269e-17 N, Fcold=7.75611e-18 N,
k=7.67216e-9 N/m, qhot=10.0268 nm, mass=4.89942e-14 kg (bare stack),
t90=9.8295 ms with no links, noiseless R10=50.499%; weak variance
ceiling 3.41337e-19 m² (0.58424 nm RMS). 1,888,197 pupils occupy
0.00906335 m²; area-equivalent square ~95.2 mm side,
rectangular group at 1375x1375 pupils ~220 x 41.25 mm. Already far
larger than a localized spatial element, before extra mass, spatial
independence or angle constraints. Floor is not a passing size.

Best finite group score 0.47011, 32x32=1024 sites, H=30, segmented
48-pair TiO2, tap .012, phi700=1.8, link area 1e-16 m², edge ratio .1.
At 358.15 K: Tweak/Tdark/Trecovery ~44.6605%, glare R=43.6719%,
background >=97.0307% over sampled transitions, t90=8.18461ms.
Local thermal RMS max=14.7466 nm. Aligned bright min displacement
0.997207 of hot target, dark max 0.103466; straddled bright minimum
0.548940, dark maximum 0.548939. Strong coupling protects only aligned
illumination, not thermal contrast at these group sizes.
In the infinite-strong-coupling limit a group half hot, half weak
moves to (Fhot+Fcold)/(2k), approximately 0.55 qhot, defeating independent
response unless its footprint is permitted to blur.

Best flexural bridge: 160 µm x 50 nm x 20 nm, optimistic zero stress,
k_b=1.46484e-8 N/m, mass 4.96e-16 kg, kcross/k=1.9093,
noiseless weak T=55.34%, glare R=29.34%, t90=9.879ms.
Minimum ratios at 1kPa and 1MPa rise to 2.724 and 816.543.
No pass even before thermal noise. Flexural bending avoids an atomic
axial cross section but this screen cannot meet required isolation.
Long folded beams or disconnected substrates are not globally ruled
out; they incur footprint, mass and residual-stress constraints.

## Literature and limits

Tsaturyan et al., Nature Nanotechnology 12, 776–783 (2017),
https://www.nature.com/articles/nnano.2017.101, demonstrate localization
and dissipation dilution for high-Q silicon nitride modes. NIST,
https://www.nist.gov/publications/phononic-bandgap-shield-high-q-membrane-microresonators,
reports suppression of resonant substrate drive. Neither establishes
small DC elastic compliance/cross-coupling or reduced *equilibrium*
kBT/K position variance for a prescribed static spring. A high Q
can also slow passive settling. V42 does not use phononic isolation
as free noise suppression.

Missing: full finite-disk EM, dispersion and temperature-dependent
coatings, actual return-path geometry, photon shot/bunching noise,
damping realization, preload/stress distribution, finite-device
coherent image formation, arbitrary pattern/angular coverage and
environmental durability. A reduced-order pass is not fabrication
qualification. An exact local power failure cannot alone exclude
every coherent optical architecture; the thermal floor is model-
specific. No new mechanism has met the original requirements.
Prioritize architectures supplying proportionally more independent
optical momentum per mode without increasing moving mass, or a
different passive transduction mechanism. Do not simply enlarge
mechanically collective regions, invoke high Q, or count gain twice.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s simulation -v
OPENBLAS_NUM_THREADS=1 python simulation/v41_localized_distributed.py \
  --v40 v40.json --output corrected-v41.json
OPENBLAS_NUM_THREADS=1 python simulation/v42_isolated_groups.py \
  --v41 corrected-v41.json --archived-v41 archived-v41.json --output v42.json
```

Archived numerical results were compared locally and supplied to optional
legacy audit; CI regenerates corrected V41 and consumes that artifact
without requiring a historical download. Therefore CI V42's three
archive audit counters will be zero by design, unlike the local
historical audit. Other summaries should agree within tolerance.
63 local regression tests passed. No remote write occurred.
