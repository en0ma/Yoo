# V41 — localized mirrors and distributed elastic modes

**V42 erratum:** The original V41 force routine overwrote pupil overlap
with reflected encounter gain, inadvertently multiplying glare force by
a second encounter factor. Archived V41 counts and best-case figures below
are historical, not valid predictive results. The corrected implementation
and re-audit are in V42; no physical qualification was established.

## Provenance and objectives

Read-only research based on en0ma/Yoo PR #1 head
20252d038c6c9466fbc851644de6a84b56b66af3, CI 52109259459, artifact
17976487629. Archived ZIP SHA-256
3cfd70780db6b708b7ffeda2ec53c356ab6f6e2cae4ac7deb2caf37956b42e88.
Compared archived CI JSON to independent saved local V40 JSON:
340,202 numeric leaves, zero outside rtol 2e-7 / atol 1e-13,
zero Boolean changes. Baseline V40: 3/5184 coarse, 58/140 refined,
40 refined nonzero-loss, 0/480 slab, zero fully robust or qualified.
V41 does not revisit exchange reservoirs, Kerr media, preloaded
buckling, or assume an unphysical whole-tile ultralight mirror.

Targets retained: passive no external pump or feedback, 10 lux
(illustrative 300 lm/W, 0.033333 W/m²), >=50% matched glare reflection,
>=95% simultaneous useful background and weak selected-mode transmission,
10 ms rise, 100 ms recovery, 400–700 nm, 253.15–358.15 K; ultimate
0–75 degrees, TE/TM. No requirement relaxed. This is an upper-envelope
architecture diagnostic, not a claim of a working device.

## Model

One selected angular mode per 160 x 30 µm pupil, Gaussian spread 0.02°,
glare/background separation 0.5°, nominal normal incidence; weak glare
0.1 times bright, background 0.1 times bright unless otherwise stated.
Each pupil has its own drive reflector. No incoherent pooling into one
diffraction-limited mode. V40 rank-one reciprocal balanced readout and
its independent tap are retained. Phase at 700 nm is 1.8 rad, displacement
q=1.8*700nm/(4*pi*H). Readout H=1 or 10 and loss per encounter; grants
zero mean readout force, no excess force noise, ideal registration.

For each physical proxy, moving mass = pi*r²*sum(rho_i*d_i); no support
mass unless explicit stress factor. Air-suspended layer stack transfer
matrix independently evaluates TE/TM plane-wave R,T at each wavelength and
8 cone samples, R+T=1 for lossless and A=1-R-T for absorbing films.
Material proxies: SiO2 n=1.46 rho=2200; Ta2O5 n=2.16 rho=8730;
TiO2 n=2.4 rho=4260 kg/m³, nondispersive optimistic nominal properties.
DBR quarter-wave 550 nm, segmented 450/550/650 nm, or chirped 410–690 nm
with 6/12/24/48 pairs. Silver free film 25/50/100/200 nm uses interpolated
room-temperature Johnson-Christy n,k (five tabulated wavelengths;
rho=10490 kg/m³). Reflectivity checked on 1 nm grid at cone quadrature,
readout on 31 wavelengths. Neither is continuum certification or
a full-vector solution for a finite disk. No assertion of realized
loss or temperature independence. Focus waist w=lambda/(pi*NA);
circular intercepted fraction c=1-exp(-2*r²/w²), optimistic scalar
Gaussian relay. Finite aperture diffraction, walk-off, edge scattering,
coating stress and support geometry are not solved; a thick stack with
diameter comparable to thickness is especially suspect.

For incident tapped power P, probability of another encounter
s=cR(1-loss), momentum per incident ray = P*c*(2R+A)*cos(theta)/c_light.
Sum of n encounters = (1-s^n)/(1-s). Average over the spectral and
angular distribution after summing each ray: no replacing nonlinear
gain by function of mean R. Transmitted/absorbed/clipped beams exit.
No cavity resonance or externally powered gain. Each encounter needs
physical redirection; 10,000 encounters are not a realized relay
(V40 illustrative 2 mm/encounter gives 20 m per channel).

Uniform hot and cold forces from the V40 pupil overlap moments. Fixed
ground spring k=Fhot/q, mass m=m_coating+2*rho_link*A_link*pitch.
The square lattice has free edges, uniform local mass including edge
ballast, pitch=sqrt(pupil area)=69.28 µm (area-preserving lattice;
real rectangular tiling requires redesign). Adjacent generalized
displacements coupled by ideal axial spring kc=E*A_link/pitch,
E=150 GPa, rho_link=3100 kg/m³. This grants a kinematic mapping to a
longitudinal link; out-of-plane flexures are NOT automatically axial.
No link mass or stiffness treated as free. Uniform displacement
unchanged by coupling; damping b=2sqrt(k*m) per node, critical for
uniform mode only. Modal eigenvalues k+kc*(lambda_i+lambda_j),
lambda_j=4*sin²(pi*j/(2*side)). Internal modes underdamped; step response
computed analytically, including half-plane illumination. Sound-speed
proxy pitch*sqrt(kc/m) bounded by sqrt(E/rho_link).

Thermal covariance = kBT K^{-1}. Exact mean diagonal from spectrum;
conservative maximum diagonal bound from squared cosine-eigenvector
bounds (zero mode 1/n, others <=2/n), clipped by kBT/k. Exact corner
diagonal independently computed. Uniform-mode suppression alone is
not credited. With uniform mean q, Gaussian phase average
E exp(i*phi/2)=exp(i*slope*q/2)*exp(-slope²*variance/8). Jensen lower
bound on coherent matched reflection is a*sin²(phi/2)*exp(-slope²*vmax/4)
times second overlap moment, a=(1-tap)*(1-loss)^H.
Transmission lower bound uses real transmission amplitude with maximum
variance, taking a conservative positive-part mean bound if amplitude
can be negative. For the first lobe, background transmission is bounded
over rise/recovery. Isolated local cases also evaluate exact Gaussian
power expectation via V40. Passes are sufficient under the modeled
assumptions, not a proof of impossibility for all lower-bound failures.

For independent angular channels, two coordinates with parasitic cross
spring x*k, forces F and .1F, q1/q=(1+1.1x)/(1+2x),
q2/q=(.1+1.1x)/(1+2x). Noiseless perfect-overlap weak transmission
a*cos²(phi*q2/(2q)). Coupling identical angular sectors across pupils
must not couple different angular sectors. Ideal optical sorting is
not itself a mechanical isolation mechanism.

## Literature and material caveats

- Kyoto Thin-Film Materials Institute, optical film n/density table:
  https://www.hakumaku.com/en/product.php (nominal constants, not full
  thin-film dispersion or deposition-specific measurements).
- Rodriguez-de Marcos et al., self-consistent optical constants of
  SiO2/Ta2O5 films: https://refractiveindex.info/?book=Ta2O5&page=Rodriguez-de_Marcos&shelf=main
- Johnson & Christy, Phys. Rev. B 6, 4370 (1972),
  https://doi.org/10.1103/PhysRevB.6.4370; numerical interpolation from
  https://www.svc.org/clientuploads/directory/resource_library/06_239.pdf#page=5
  (Table 2, room-temperature measured film values).
- NIST photonic-crystal membrane work,
  https://www.nist.gov/publications/ultrahigh-reflectivity-photonic-crystal-membranes-optimal-geometry
  reports cavity reflectivity 0.99982; it is not evidence for 400–700 nm
  broadband high reflectivity over a focused angular cone.
- Li et al., Optics Express 33, 8203 (2025),
  https://doi.org/10.1364/OE.550826, simulated 100 nm SiN membrane
  with high reflectivity at three discrete near-IR wavelengths,
  not continuous visible-band performance. V41's perfect 20 nm
  reflector is therefore a clearly hypothetical control only.

## Reproducibility

```sh
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s simulation -v
OPENBLAS_NUM_THREADS=1 python simulation/v41_localized_distributed.py \
  --v40 v40.json --output results/v41.json
```

CI job consumes the V40 artifact and exports diagnostic JSON/logs.
No repository push or merge is included in this patch.

## Numerical results (local run)

| Screen | Cases | Uniform timing passes | Conditional full optical/timing passes |
|---|---:|---:|---:|
| Localized stack/film, uncoupled | 3,360 | 556 | 0 |
| Linked distributed array | 6,672 | 6,512 | 1,442 |
| Hypothetical perfect 20 nm mirror control | 252 | — | 39 |

280 mirror configurations, 54 stress configurations (17 conditional
passes), 24 fixed-spring angular robustness trials (4 of 12 each for
realistic proxy and hypothetical best; only normal incidence). 0
qualified. The distributed sweep is targeted at timing survivors, not
a prevalence estimate. 1,433/1,442 use 10,000 encounters (943 H=1,
490 H=10); nine use 100 encounters, H=10, all one-million-site arrays.
No one-drive-encounter or silver-film case passes. 962 of 1,442 have
diameter/thickness >=1; 684 >=2, a geometry flag only, not a validated
finite-size mirror. For silver, the JSON field "pairs" denotes film
thickness in nm, not layer count.

Best exact isolated Gaussian score 0.91742; best conservative isolated
score 0.91157. Best isolated 358 K weak matched T=86.60% (bound);
timing 1.152 ms, so thermal noise is the remaining model bottleneck.

Best uniform distributed proxy nominal: segmented 48-pair TiO2/SiO2,
radius 4 µm, NA .25; stack 7.271 µm, diameter/thickness 1.100, coating
mass 1.08876e-12 kg, link mass 4.29549e-15 kg, total 1.09306e-12 kg/site
(228 times V40's ideal tile moving mass of 4.8e-15 kg). 1000x1000
pupils = 0.0048 m². Tap .012, 10,000 encounters, H=1, other roundtrip
loss 1e-4. Effective force encounters 6196.50, Fhot 4.97932e-13 N/site,
ground stiffness 4.96603e-6 N/m, coupling stiffness 21.6506 N/m,
coupling cross section 1e-14 m², qhot 100.268 nm, t90=1.82488 ms.
At 358.15 K: conservative thermal RMS <=46.28 pm per site, R=58.1310%,
R10=58.1310%, simultaneous useful T=98.3081%, weak T=96.5821%,
100ms recovery T=96.5821%, score 1.01665. Thermal RMS is an equilibrium
bound for an ideal connected grid, not measured vibration. Coupling
ratio kc/k=4.36e6 and elastic speed 308 m/s. Strong uniform-field
performance does not establish independent spatial or angular operation.

Fixed-spring best proxy passes only 4/12 normal trials; scores near
0.369 at 60° and 0.112 at 74.5°. Same for the hypothetical material.
In half-array illumination of actual best grid, brighter mean
q/qhot=0.55841 and darker mean=0.54159; boundary dark coordinate
0.549975. Its ideal noiseless perfect-overlap weak transmission is
41.45%, not 95%. At 10 ms this is effectively settled, so latency
does not resolve the spatial smearing. All confirmed uniform passes
have kc/k >=435.97; not every possible patterned exposure was scanned.
This is a strong incentive to research small independently isolated
groups, not a proof that every elastodynamic architecture fails.
Two angular channels require kcross/k <=0.02963 even with zero thermal
noise and ideal overlap for the nominal parameters: 0.03 gives 94.982%,
0.1 gives 91.473%, 1 gives 64.501%. In-plane array coupling and
inter-channel leakage must be separately engineered.

Stress grid varies radius 1.2/4/8 µm, extinction 0/1e-5/1e-4,
moving support mass factor 1/3, loss 1e-4/1e-3/.01, retuning ground
spring per design at nominal incidence (not fixed-device robustness).
17/54 pass; no pass at 1% path loss. Only the 1.2 µm proxy has passes
at loss .001, but diameter/thickness .330 is especially dubious.
At 4 µm radius, five pass, all loss 1e-4. At 8 µm, three pass.
A broad-angle spatial bank lower-level phase-space estimate for both
pols is 2*A*pi*sin²75°/lambda². If each is assigned a distinct disk,
the sum of projected disk areas divided by pupil area is 87.67,
974.12 or 3896.47 for these radii at 550 nm. This is a packing
diagnostic, not a general etendue proof for all 3D or multiplexed
architectures. A shared actuator can avoid this area count only if
it preserves independent nonlinear angular selection; ordinary
elastic coupling demonstrably does not.

No full-vector finite-disk calculation, angle/polarization relay or
path layout, measured coating dispersion/loss vs temperature,
thermoelastic drift/stress, shot/bunching and readout backaction,
damping mechanism, gravity, vibration, fatigue or automotive
qualification. The simulated geometry assumes ideal links and
perfect aperture registration; 300 nm spectral span plus full field,
etendue and independent readout remain unsolved. Reset requires no
external drive in the harmonic model but practical dissipation and
fluctuation consistency are unresolved. V42 should prioritize a
bounded-size spatially independent mode-group architecture and a
physical low-loss optical return/readout design rather than assuming
all 1,442 conditional points are buildable. No change to GitHub.
