# V36: reservoir interaction and spectral power audit

Base: PR #1, head f067c429d97fb7782d46f4bcfe2d86144438fdec; CI run 52019469339.
Research diagnostics only. No qualified material, no automotive validation.

## What changed

* Independently reconstructs every archived V35.0 row from its parameters and all V35.1 rows from their parent candidates; checks the values and pass flags.
* Tests a distinct interlayer-exciton direct Hartree interaction using a parallel-sheet electrostatic potential; compares with the archived exchange bound.
* Corrects the duplicated incident power across independently modeled spectral reservoirs. At each temperature and angle, a single 10 lux / 300 lm/W power budget is partitioned over the five wavelength samples. Fixed power fractions are optimized across all angle/temperature scenarios.
* Inverts homogeneous linewidth requirements from the original grid, retaining its lifetime floor, acoustic scattering and reverse-transfer broadening. Also tests 100x Q as an explicitly hypothetical target, not an engineering prediction.
* Evaluates exact linear reversible capture/reservoir population step response: 90% rise within 10 ms and 90% recovery within 100 ms. These are historical population proxy targets, not measured optical response.
* Separates bound overlaps from discrete screened-exchange grid overlaps. For positive electron/hole masses and total exciton mass M, reduced mass satisfies mu/M <= 1/4; V35.1's 0.5 fraction is not physical.

## Equations and assumptions

V35.1's ideal 2D exchange U = C E_b a^2 reduces to C Ry a_B^2/mu. Combining with E_b >= kBT gives U <= 4 C Ry^2 a_B^2/(epsilon^2 kBT). At 358.15 K, C=12, epsilon=1, this is 8.06208e-4 eV um^2.

For two parallel sheets of opposite charges separated by d, the direct repulsive pair potential of aligned indirect excitons is
V(r)=2 k_e e^2/epsilon [1/r-1/sqrt(r^2+d^2)].
Its two-dimensional Fourier transform is U(q)=4 pi k_e e^2/(epsilon q) [1-exp(-qd)].
At q=0 the limit is 4 pi k_e e^2 d/epsilon. Binding cannot exceed the attractive interlayer well depth k_e e^2/(epsilon d). Requiring that depth >= kBT gives a generous necessary d <= 46.66 nm at epsilon=1 and 85 C; U(0) <= 8.443e-4 eV um^2. Actual binding is smaller due to kinetic energy. A sum of this and the ideal exchange ceiling is only a deliberately optimistic additive diagnostic, not a jointly realizable bound or a general many-body theorem. The direct kernel is nearly flat at q=1/L, L=158.717 um: U(q)/U(0)=0.999853. This does not establish the compensated angular-selective kernel assumed in V35.

For each wavelength i, let l_i=max over angles/temperatures of the V35 lower U bound at full power, and h_i=min of the upper bound. Partition power by fixed fractions w_i >=0 with sum w_i=1. Then l_i <= U w_i <= h_i. A feasible allocation exists iff all l_i <= h_i and sum l_i <= U <= sum h_i. Equal power requires U >= 5 max l_i. A common pooled reservoir would require a different coupled kinetic model and is not covered by this argument.

The inverse linewidth scenarios scale the archived width parameter, not a measured pure-dephasing term. They retain max(scaled width, hbar/tau_x), plus photon leakage, reverse transfer and acoustic terms. Width, Q, absorption, transfer efficiencies, momentum selectivity, and material composition are not physically linked by this model; any overlap is a conditional resource-window result.

## Reproducibility

From the two unpacked CI artifacts:
```sh
python -m unittest discover -s simulation -p 'test_v36_reservoir.py' -v
python simulation/v36_reservoir.py --inverse inverse.json --microscopic microscopic.json --output results/v36.json
```

CI appends a dependent job to the existing workflow, with no changes to existing numeric jobs. It fails on mismatched archived artifacts, malformed rows, unit-test failures, or runtime errors; it intentionally does not fail because the scientific search finds no feasible candidates. The JSON includes all diagnostic rows. No claims of actual scattering, haze, simultaneous incoherent background preservation, or safety qualification are made.

## Next gate

Do not raise Q or reduce linewidth independently and call it a material. Derive those properties from the same material and geometry, including exciton binding, homogeneous and inhomogeneous broadening at 85 C, radiative and nonradiative loss, acoustic scattering, reciprocal capture bandwidth/packing, and momentum-selective interaction. Only then run coupled spectral and angular Maxwell + kinetics validation with realistic simultaneous source spectra, absolute transmission, reflection and absorption. A common-mode local dipole interaction is not an adequate substitute for the required nonlocal kernel.

## Local numerical results

| Scenario | Minimum required U (eV um^2) | Fixed-allocation windows | Optimistic additive-budget overlaps | Screened-exchange grid overlaps | Timing passes |
|---|---:|---:|---:|---:|---:|
| archived | 1.10545 | 7080 | 0 | 0 | 12096 |
| width_0.0001x | 1.27092e-06 | 11328 | 996 | 386 | 12096 |
| width_0.001x | 1.14084e-05 | 11328 | 624 | 178 | 12096 |
| width_0.01x | 0.000112783 | 11328 | 264 | 40 | 12096 |
| width_0.1x | 0.00112585 | 9480 | 72 | 0 | 12096 |
| zero_pure_dephasing | 1.53409e-07 | 11328 | 1152 | 588 | 12096 |
| zero_pure_dephasing_100x_Q | 5.67782e-09 | 3792 | 864 | 568 | 4320 |

Each scenario has 12,096 rows. None constitutes a validated optical candidate. Original V35.0 was regenerated from the exact workflow and all numeric row values agreed within relative 2e-7, absolute 1e-13 tolerance. V35.1 independent reconstruction agreed on all 10,080 rows; 4,704 valid under its own gates, 3,360 with physical reduced-mass fraction and no exchange passes.
