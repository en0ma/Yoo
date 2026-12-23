# GlareShield — research brief and decision log
Updated 2026-12-23 | V17.6 | Research only; no qualified product.

## Objective
A full transparent windscreen treatment that selectively reflects uncomfortable headlight glare, preserves the driver's surrounding view and does not rely on general darkening or absorption. Prefer a self-powered chemical surface. Electrical actuation is a reference, not a replacement for the original goal. Reflection necessarily reduces transmission of the selected rays; passive linear optics cannot distinguish intensities of otherwise identical modes. Cancellation of independent broadband incoherent headlights is not a practical primary mechanism.

## Exploratory acceptance targets
Relative inactive and activated useful-light transmission >=95%; additional glare reflection >=50 percentage points; 10 lux trigger in 10 ms; recovery <=100 ms; -20 to 85 C; haze <1%; transparent failure; preserve image quality and polarization/angle coverage. Up to 2% trigger absorption is an exploratory assumption, not user approval to darken. Test actual headlight spectra and background, both polarizations, 0–75 degrees, multiple azimuths. Relative transmission is not legal glazing compliance. No road use before independent safety and regulatory qualification.

## What we tried
| Approach | Finding / decision |
|---|---|
| Multilayer dielectric and dual-handed cholesteric LC (through V14.8) | Ideal 4 um per handed layer gave >=58.9 pp additional reflection at sampled angles, inactive relative T >=98.1%; activated reflection also rejects useful light. Not primary architecture. |
| Bragg, chirped and multiplexed gratings (V15–16.6) | Uniform grating sweep 225 cases, zero joint passes; multiplexed 240 cases, zero joint passes. Spectral/angular overlap. |
| RCWA dielectric metasurfaces (V15.5–16.6) | Zero-order, inverse and nonlocal designs: no selected geometry meets joint glare and useful-light targets. Numerical convergence and singularities encountered. |
| Microlens relays (V15.2–16.9) | Ideal periodic rays can restore angle, but diffraction, aliasing and image quality remain problems. Scalar phase-screen model showed nonphysical flux >100%; not a validated device. |
| Molecular chemistry | RDKit/xTB/PySCF screens of azo, amino, push-pull and ortho-fluoro-amino azobenzene. Push-pull TDA visible transition ~532 nm, oscillator strength 0.129; PBE0/def2-TZVP single-point Z-E difference ~0.431 eV. Neither is measured yield or available mechanical work. Constrained paths are not transition-state barriers. BODIPY/FRET considered, no measured coupling. |
| Photon statistics, reservoirs and kinetics (V14–17) | Weak light, false triggers and reset energy constrain direct switching; assumed independent domains and synthetic spectra limit predictions. |
| Cooperative host, ferroelectric charge and domain walls (V17.1–17.3) | Mean-field response conditional on strong bias; direct photocharging and tested bulk wall displacement inadequate. |
| Surface anchoring (V17.4–17.5) | Soft low-viscosity host can conditionally fit mechanical budget; molecular torque model required optimistic coupling and lacked energy constraint. |
| V17.6 | Executed 3456 configurations, 85 pass ideal on-resonance reflection/recovery and optimistic work budget; 29 at 10 lux, eight at assumed 19% quantum yield. Best of those eight: 92.77% ideal reflection, 0.09867 uJ/m2 work vs 0.12049 uJ/m2 budget, 5 um host, K=0.5 pN, viscosity=0.001 Pa s, 10x assumed torque gain, 10 ms molecular lifetime, 0.995% absorption. Not measured or directional. |

## Current direction
Sparse visible photoswitch (push-pull azo, potentially antenna/spacers) controlling a pre-engineered anisotropic reflective host through cooperative anchoring. Do not assume gain creates energy. V17.6 uses prescribed torque and rejects trajectories exceeding cumulative photon-derived work budget; it does not model microscopic gain, thermal noise, repeated cycles or actual energy storage. Ideal scalar Bragg response is not a broadband directional result. Some earlier exploratory local results have not been independently reproduced; treat them as provisional.

## Next gates
1. Measure or derive actual surface absorption, quantum yield, anchoring torque, coupling efficiency, viscosity and elasticity vs temperature. Explicitly test spacer/packing effects and thermal false activation.
2. Establish repeatable energy-conserving activation/reset under calibrated 1–100 lux; reject if no physically supported gain.
3. Independently solve directional broadband reflection and image preservation using converged vector electromagnetic modeling (RCWA/FDTD). Local activation alone does not separate overlapping rays.
4. Test 25 mm coupons: bare glass, static reflector, electrical reference, chemical-only and combined controls; integrating sphere, angular spectra, haze, ghost images, response time, cycling and environmental stability.
5. Only after these gates: integrated prototype and independent automotive safety/compliance assessment.

## Reproducibility
Existing simulation branch: glareshield/simulation-ci, PR #1. GitHub Actions includes MEEP, GRCWA, RDKit, xTB, PySCF, OpenMM, ASE, LAMMPS and FEniCSx. Successful workflow execution is not qualification. Excited-state scan run 51289089096; check live status. Local exploratory datasets are not all committed; this brief is a summary, not a complete reproducibility archive. Scope workflow triggers to relevant paths in future; documentation commits may retrigger broad workflows. No validated chemical formulation or road-ready product.


## V21 research reset (supersedes prior architecture priorities)
User objective: permanent transparent material with intrinsic intensity-dependent partial reflection of bright visible sources, without chemical switching, activation cycles, external power, tracking, or general darkening. Preserve visibility of the source and simultaneous weak scene light, day and night. Archive earlier architecture investigations. Prioritize electronic nonlinear susceptibility, measured low-irradiance reflection, absorption and broadband transparency; test mixed incoherent sources and daylight backgrounds. Lux is only a spectrum-dependent proxy for irradiance. V21.1 ideal positive-Kerr matched interface (n0=1.5, 300 lm/W, transmitted irradiance approximation) screened 195 combinations, 22 hypothetical target passes, zero validated materials. At 10 lux required n2 for 10/25/50% reflection is 46.25/120/434.56 m2/W. This is a phenomenological interface benchmark, not a universal bound or material prediction. Next: measured material-property database, electronic hyperpolarizability and loss screening, then nonlinear Maxwell validation. No road use before independent safety and compliance.
