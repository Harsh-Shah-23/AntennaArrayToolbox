# Antenna Array and ESPAR Toolbox (MATLAB / Octave)

![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg) ![Tested on GNU Octave 8.4.0](https://img.shields.io/badge/tested-GNU%20Octave%208.4.0-informational.svg) ![MATLAB: not yet tested](https://img.shields.io/badge/MATLAB-not%20yet%20tested-lightgrey.svg)

Two **independent** applications for antenna pattern synthesis and optimisation:

| | Conventional array application | ESPAR application |
|---|---|---|
| Antenna | uniform linear array (ULA), optional non-uniform spacing | one driven dipole inside a ring of parasitic dipoles with tunable reactive loads |
| Controlled quantities | complex excitations (amplitude, phase), optionally element spacing | parasitic reactances `X_n` only |
| Element currents | prescribed | **induced** by mutual coupling, `I = (Z_ant + Z_load + Z_source)^-1 V` |
| Pattern model | array factor (x element pattern) | superposition of the far fields of the induced wire currents |
| Entry points | `array_gui`, `main_antenna_array_project` | `espar_gui`, `main_espar_project` |

The two applications do not share antenna models, optimisation variables or GUIs. They share only neutral utilities
(PSO/GA engines, seeding, struct merging, plotting helpers, the beam-metric routine). The cross-application utility
`src/comparison/compare_espar_vs_array.m` is the only place where both models meet.

> **Verification status.** Everything was executed and tested on **GNU Octave 8.4.0** only. MATLAB was not available; the GUIs
> were exercised by calling their callbacks headlessly, not by hand. The code uses base functions common to both environments (no toolboxes),
> but MATLAB-specific problems are possible. No real HFSS data has been used anywhere in this repository.

## Contents

[Motivation](#1-motivation) · [Feature status](#2-feature-status) · [Quick start](#3-quick-start) · [Example results](#example-results) · [Conventional array](#4-conventional-array-application) · [ESPAR](#5-espar-application) · [Impedance accuracy](#6-impedance-accuracy-investigation-of-the-z12-and-z11-discrepancy) · [GUI usage](#7-gui-usage) · [HFSS integration](#8-hfss-integration-not-tested-with-real-data) · [Example configurations](#9-example-configurations) · [Validation](#10-validation) · [Known limitations](#11-known-limitations) · [License](#12-license-and-contributing) · [References](#13-references)

## 1. Motivation

A phased array needs one RF channel, amplitude control and a phase shifter per element. An **E**lectronically **S**teerable **P**arasitic
**A**rray **R**adiator drives one element only; reactive loads on the parasitic elements change the currents that mutual coupling induces in them, and
thereby the pattern (R. F. Harrington's reactively controlled arrays, ref. [2], already considered a circular array of seven dipoles). The price is that the currents cannot be assigned
independently: array-factor synthesis does not apply and the coupled impedance matrix must be modelled.

## 2. Feature status

| Status | Features |
|---|---|
| **Implemented and tested** (Octave suites, 91 + 77 checks) | Conventional: uniform / binomial / Dolph-Chebyshev / Taylor synthesis, custom excitation, beam steering, exact null steering, multi-beam superposition with per-beam metrics, non-uniform element positions, PSO and GA for PSLL under HPBW/pointing/null constraints with optional spacing variables (uniform or non-uniform, min/max limits), metrics and directivity (closed form and numerical), design/evaluate/compare/export functions. ESPAR: thin-wire MoM port-impedance matrix (vs NEC2, see section 6), induced currents, reactive loads (sign convention, finite Q), far field and radiated power, performance metrics, PSO/GA on reactances (5 objectives, continuous and discrete states, limits), steering sweep with exact symmetry rotation, same-element phased-array comparison, Touchstone/CSV import mechanics |
| **Implemented, not fully validated** | Absolute ESPAR impedances against HFSS or measurements (only NEC2 comparison); far field of imported matrices (sinusoidal-current approximation, no efficiency/gain); the 7-element ULA vs ESPAR comparison (model-level, different footprints); finite-Q load and wire-loss efficiency (energy-balance tests only); both GUIs (callbacks run headlessly in Octave, no manual MATLAB test); MATLAB compatibility of all code; heuristic optimisers (tests check constraints, reproducibility and monotone convergence, not global optimality); spacing optimisation near grating-lobe conditions |
| **Planned** | Ground plane / feed / balun models; matching-network co-optimisation; HFSS embedded element patterns; frequency sweeps; Pareto optimisation; elevation steering and 3-D objectives; App Designer GUIs; continuous integration |

## 3. Quick start

Get the code with *Code > Download ZIP* on GitHub or `git clone` the repository, then start MATLAB or Octave in the project folder:

```matlab
main_antenna_array_project        % conventional demo (edit parameters at the top)
main_espar_project                % ESPAR demo
array_gui                         % conventional GUI
espar_gui                         % ESPAR GUI
addpath('tests'); run_validation_tests; run_espar_validation_tests
```

Requirements: MATLAB R2016b+ (base MATLAB, no toolboxes) or GNU Octave >= 8 (tested with 8.4.0 only). The reference-data generator `tests/reference/nec_reference.py` additionally needs Python with `numpy` and `PyNEC`; it is optional because its output is stored in `tests/reference/*.csv`. `setup_paths('conventional' | 'espar' | 'all')` adds the source folders; all entry points call it.
Set `cfg.out.visible = 'off'` for batch runs; `cfg.out.saveData = true` additionally writes `.mat` files (off by default, they are git-ignored).

### Project structure

```
LICENSE  README.md  .gitignore   MIT license, this file, ignore rules (figures under results/ and docs/images/ are tracked)
setup_paths.m                    path helper
main_antenna_array_project.m     array_gui.m        conventional application entry points
main_espar_project.m             espar_gui.m        ESPAR application entry points
src/conventional/   ULA application: configuration, synthesis (weights_*, custom_weights, multibeam_*), null_steering, analysis,
                    optimisation problem (build_problem, cost_function, x_to_design), array_build_design / array_evaluate /
                    array_apply_nulls / array_optimize / array_compare_techniques / array_export_results (GUI back end), run_project, plots
src/espar/          ESPAR application: espar_default_config, espar_geometry, espar_mom_impedance, espar_import_zmatrix, espar_build_model,
                    espar_embedded_pattern, espar_load_impedances, espar_currents, espar_analyze, espar_cost, espar_optimize,
                    espar_steering_sweep, compare_espar_equal_count, espar_plot_*, run_espar_project
src/shared/         optimize_pso, optimize_ga, set_seed, merge_struct, pattern_metrics, get_palette, make_figure, save_figure, plot_convergence
src/comparison/     compare_espar_vs_array (needs both applications: setup_paths('all'))
tests/              run_validation_tests (91 checks), run_espar_validation_tests (77 checks), logs, reference/ (NEC2 data + generator script)
examples/           sample_configs, espar_sample_configs, impedance_accuracy_study, make_gui_screenshots
docs/               impedance_accuracy.md, images/ (GUI panels)        results/  demonstration output
```

### Example results

All figures were produced by the code in this repository (`main_antenna_array_project`, `main_espar_project`) under GNU Octave; the full set is in `results/` and `results/espar/`.

| Conventional array | |
|---|---|
| <img src="results/02_conventional_polar.png" width="400"><br>Polar array factor: uniform, binomial, Dolph-Chebyshev (30 dB), Taylor (30 dB, n-bar 6) | <img src="results/05_beam_steering.png" width="400"><br>Beam steering |
| <img src="results/07_null_steering.png" width="400"><br>Null steering | <img src="results/17_multibeam.png" width="400"><br>Multi-beam superposition |

| ESPAR | |
|---|---|
| <img src="results/espar/03_steering_polar.png" width="400"><br>Azimuth steering (0, 30, 60, 120 deg) by changing only the parasitic reactances | <img src="results/espar/09_induced_currents.png" width="400"><br>Induced element currents |
| <img src="results/espar/10_pattern_3d.png" width="400"><br>3-D pattern | <img src="results/espar/12_comparison_equal_element_count.png" width="400"><br>ESPAR vs a 7-channel phased array of the same dipoles |

## 4. Conventional array application

* Angle `theta` from broadside, `u = sin(theta)`, positions `x_n = (n-(N-1)/2) d` (wavelengths), time dependence `exp(+jwt)`.
* `AF(theta) = sum_n w_n exp(j 2 pi x_n sin(theta))`; steering phases `-2 pi x_n sin(theta_0)`; Chebyshev `T_{N-1}(x0 cos(psi/2))` (exact inverse DFT);
  Taylor n-bar (continuous-aperture formula sampled at the elements, therefore approximate); null steering `w = w_ref - C (C^H C)^-1 C^H w_ref`;
  directivity `D = |AF|^2_max / (w^H G w)`, `G_mn = sin z / z`, `z = 2 pi (x_m - x_n)`.
* **Custom excitation:** `cfg.synth.custom_amp` (N amplitudes) and `custom_phase_deg` (N absolute phases); the steering angle is ignored (the phases define the beam).
* **Multiple beams:** `w = sum_b c_b w_b`, normalised so the total excitation power equals that of one beam. Each of `B` equal beams therefore loses about `10 log10(B)` dB of directivity and the sum creates cross terms:
  beams closer than about a beamwidth merge and shift, and the PSLL outside the beams worsens. `multibeam_analyze` reports peak direction, level, local HPBW, the deepest valley between neighbouring beams and the PSLL outside all beams.
  Default demo (16 elements, Chebyshev, beams at +-25 deg): peaks at +-24.75 deg, HPBW 8.5 deg, PSLL outside the beams -24.4 dB (single beam -30.0 dB), directivity 8.53 dBi (single beam 11.39 dBi).
* **Spacing optimisation:** `cfg.opt.spacingMode = 'uniform'` adds one common spacing, `'nonuniform'` adds N-1 adjacent spacings, all limited to `[dMin_lambda, dMax_lambda]`; `dMin` is the minimum-spacing constraint.
  The steering phases follow the decoded positions. `cfg.opt.targetPSLL_dB` (desired PSLL) makes levels below the target count only weakly. A larger spacing also enlarges the aperture, so part of the improvement comes from aperture, not from the optimiser alone; keep `dMax` below the grating-lobe limit.
* Default result (`results/console_output.txt`): uniform -13.15 dB PSLL; Dolph-Chebyshev 30 dB gives -30.00 dB (HPBW 7.98 deg, D 11.39 dBi); Taylor -29.87 dB; PSO / GA with random start -30.84 / -30.72 dB;
  with nulls at -40 and +30 deg and phases (warm start from the null-steered Chebyshev design) -29.91 / -29.48 dB with nulls <= -61 dB. A random start of that 32-variable problem reached only about -5 to -7 dB in an earlier test, hence `cfg.opt.warmStart`.

![array GUI panels](docs/images/array_gui_panels.png)

## 5. ESPAR application

### 5.1 Model

* Driven z-directed dipole at the origin, `N` parasitic dipoles on a circle (default 6, `r = 0.25 lambda`, 2.4 GHz, `L = 0.48 lambda`, `a = 0.004 lambda`); radius, explicit azimuths, dimensions and frequency are inputs.
  Port 1 is the driven element, ports 2..N+1 the parasitic ones. A load `Z = jX` is **inductive for X > 0, capacitive for X < 0** (`X = -1/(wC)`).
* Circuit: `(Z_ant + Z_load + Z_source) I = V`, `Z_load = diag(0, jX_1..jX_N)` (+ `|X|/Q` for finite load Q), `Z_source = diag(Z_s, 0..0)`, `V = [V_s; 0..0]`: only the driven port is excited.
* **MoM impedance matrix** (`espar_mom_impedance`): Pocklington equation, reduced thin-wire kernel `G = exp(-jkR)/(4 pi R)`, Galerkin testing with triangle basis functions,
  `Z_mn = j w mu0 ∬ [T_m T_n - T_m' T_n'/k^2] G dz dz'`, singularity extraction for the self terms, optional wire loss. Port reduction `Z_ant = inv(E^T Zmom^-1 E)`.
  **Feed model:** the source voltage is spread uniformly over a gap of fixed width `g` (`model.gapWidth_lambda`, default 0.01 lambda) independent of the segmentation, and the port current is the gap-averaged current, so that `V I*` is the power delivered by the gap and `Z` stays reciprocal.
  `gapWidth_lambda = 0` gives the classical delta gap whose width is the segment length `L/nSeg` (as in NEC); see section 6 for why the fixed gap is the default.
* **Import** (`espar_import_zmatrix`): Touchstone `.sNp` (S-parameters, RI/MA/DB, N >= 3 ports, real reference impedance, `Z = Z0 (I+S)(I-S)^-1`) or CSV (`re,im` pairs, N rows).
* Far field `E_theta = j eta0 k e^{-jkr}/(4 pi r) G(theta,phi) I` with `G` the transform of the induced currents (MoM: closed-form triangle transform of the wire currents; imported matrices: sinusoidal current on each dipole, an **approximation**).
  `P_rad = I^H Q I` (Q by quadrature), `P_acc = 1/2 Re(V_in I_0*)`. Directivity `D = 4 pi U_max/P_rad`, radiation efficiency `eta = P_rad/P_acc`, gain `eta D`, realised gain additionally includes the mismatch `1 - |Gamma|^2` at the driven port.
  Imported matrices report no efficiency/gain (far field and `Z` are different models).

### 5.2 Steering and optimisation

* Variables are only the parasitic reactances, limited to `[Xmin, Xmax]`, optionally restricted to discrete states. Objectives: `direction`, `maxgain`, `sidelobe`, `null`, `unwanted`
  (`J = -wG Gain(phi0) + wS PSLL + wN sum max(0, null - target) + wU F_out + wP max(0, |peak - phi0| - tol) + wB max(0, HPBW - max)`; gain terms use realised gain). All objectives evaluate the horizontal-plane cut.
* On the symmetric ring a steering solution is rotated onto the other multiples of `360/N` by relabelling the loads (exact, tested).
* Default result (6 parasitic dipoles, `X` in +-200 ohm, PSO, `results/espar/console_output.txt`):

| target | beam | HPBW | D | realised gain | F/B | `\|Gamma\|` | Z_in |
|---|---|---|---|---|---|---|---|
| 0 deg | 0.0 | 88.7 deg | 8.92 dBi | 7.36 dBi | 10.3 dB | 0.55 | 43.8 + j60.6 ohm |
| 30 deg | 30.0 | 73.7 deg | 9.51 dBi | 7.44 dBi | 12.1 dB | 0.61 | 31.8 + j59.2 ohm |
| 60 .. 300 deg | exact | 88.7 deg | 8.92 dBi | 7.36 dBi | 10.3 dB | 0.55 | rotated loads |

  Discrete loading with 8 states loses 0.03 dB (0 deg) and 0.07 dB (30 deg) realised gain. The `null` objective (nulls at +-75 deg, -20 dB) reaches -20 dB with PSO and GA. The `sidelobe` objective shows the stochastic nature of the heuristics (PSO J = -8.7, GA J = -12.8, same seed and budget).
  Directivity-optimal designs are mismatched (`|Gamma|` about 0.55); no matching network is modelled. Parasitics shorted: D = 3.81 dBi, eta = 0.966 (copper wire loss).

![ESPAR GUI panels](docs/images/espar_gui_panels.png)

### 5.3 Comparison with conventional arrays

1. **Existing case** (`compare_espar_vs_array`): 7-element linear array of ideal half-wave vertical dipoles (d = 0.5 lambda, independent excitations, no coupling) vs the ESPAR. Different footprints (3.0 vs 0.5 lambda):

| | HPBW | PSLL | D | RF channels |
|---|---|---|---|---|
| ESPAR | 88.7 deg | -10.3 dB | 8.92 dBi | 1 |
| ULA uniform | 14.7 deg | -12.7 dB | 11.77 dBi | 7 |
| ULA Chebyshev 30 dB | 18.9 deg | -30.0 dB | 11.11 dBi | 7 |

2. **Equal element count, same elements** (`compare_espar_equal_count`): the same seven MoM dipoles at the same positions, used as a 7-channel phased array.
   Assumptions: identical wire model and frequency, horizontal-plane target, directivity of the pattern only (no losses or mismatch), ideal sources, no feed network or phase-shifter loss.

| beam at 0 deg | RF channels | D | HPBW | PSLL | control variables |
|---|---|---|---|---|---|
| ESPAR | 1 | 8.92 dBi | 88.7 deg | -10.3 dB | 6 reactances |
| phased array, ideal currents (uniform amplitude, steering phases) | 7 | 8.02 dBi | 87.3 deg | -12.0 dB | 7 amplitudes + 6 phases |
| phased array, voltage drive (same weights through `Z_s`, coupling distorts currents) | 7 | 8.58 dBi | 70.3 deg | -10.0 dB | 7 amplitudes + 6 phases |
| maximum directivity of the 7-port ring (bound, `I = Q^-1 G_0^H`, superdirective) | 7 | 11.89 dBi | 45.8 deg | -10.9 dB | 7 complex currents |

   The optimised ESPAR is 2.98 dB below the bound for any 7-channel control of this ring and 0.9 dB above the classical beamforming weights, with one RF channel. The bound needs large, highly coupled currents and is not a practical design.

## 6. Impedance accuracy (investigation of the Z12 and Z11 discrepancy)

Full tables: [`docs/impedance_accuracy.md`](docs/impedance_accuracy.md), figure `results/espar/00_impedance_convergence.png` (regenerate with `examples/impedance_accuracy_study.m`).
NEC2 reference data come from NEC2++ through PyNEC 2.4.1 (`tests/reference/nec_reference.py`, outputs stored in `tests/reference/*.csv`).

* **Cause of the "60 % error" in Z12.** The textbook `Z12(0.5 lambda) = -12.5 - j29.9 ohm` is the induced-EMF value for *sinusoidal* currents. The network port impedance of the real wires is `-20 - j32 ohm`.
  Evaluating the same EMF integral with the *actual* MoM current of the isolated dipole reproduces the network value (`-19.5 - j32.1` vs `-19.6 - j32.1` ohm), and NEC2 gives `-20.4 - j32.4` ohm: the difference is the true current distribution (non-uniform phase, about 8 deg spread along the wire), not an error in the operator.
  The operator itself was checked separately: a sinusoidal current pushed through the MoM matrices reproduces the closed forms (73.0 vs 73.13 ohm radiation resistance; Z12 at 0.25/0.5/0.75 lambda within 0.17 %).
  The real part of Z12 is a small difference of large terms and is therefore sensitive to the current phase.
* **Cause of the "low self resistance" (58.5 ohm).** That number is `Z_11` of the 7-port ring, measured with the six neighbours open-circuited; the isolated 0.48 lambda dipole (a = 0.004 lambda) is 81.1 + j19.2 ohm and NEC2 gives `61.6 + j23.8` ohm for the ring. Open neighbours at 0.25 lambda act as passive scatterers (76.8 ohm with one neighbour, 81 ohm beyond 1 lambda).
  The isolated resistance is also higher than 65-73 ohm because the textbook 73 ohm is again a sinusoidal-current value; NEC2 gives 85-86 ohm for the 0.5 lambda, a = 0.001 lambda dipole.
* **Feed-gap dependence.** The delta-gap impedance drifts with segmentation (Z12 -19.9 -> -20.8 ohm from 20 to 80 segments; NEC2 shows the same drift). A fixed-width gap with gap-averaged port current converges in the number of segments (Z12 changes 0.43 % from 40 to 80 segments) and agrees better with NEC2 for the full ring (matrix error 2.79 % vs 7.02 % for the 40-segment delta gap). It is therefore the default.
* **Remaining deviation from NEC2** (default model, 40 segments, g = 0.01 lambda): ring matrix 2.79 % (Frobenius); `Z12` of two dipoles within 1.9 % (d = 0.25..0.75 lambda); isolated dipole `Re Z11` within 1.5 %, `Im Z11` within 3.7 %; ring `Z11` reactance 19.2 vs 23.8 ohm; peak gain of the loaded ring within 0.12 dB; azimuth pattern rms deviation 0.7 dB (max 1.8 dB, near pattern minima).
  Both codes use thin-wire kernels and delta/segment feeds, so agreement with NEC2 does not prove agreement with a physical antenna or with HFSS.

## 7. GUI usage

**array_gui** (conventional)
1. Enter N, spacing, frequency, steering angle, desired PSLL (also used as Chebyshev/Taylor level and optimisation target), element type and technique (uniform, binomial, chebyshev, taylor, custom, multibeam).
   For *custom* fill the N amplitudes and N phases; for *multibeam* fill the beam angles.
2. **Generate Array**: builds the design, shows geometry and the excitation table. 3. **Calculate Radiation Pattern**: Cartesian, polar and 3-D patterns plus metrics.
4. **Steer Beam**: re-synthesises at the entered steering angle. 5. **Generate Nulls**: exact nulls at the null angles. 6. **Run PSO / Run GA**: uses the HPBW/FNBW limits, phase option, spacing mode and limits,
   iterations and population entered; convergence is plotted. 7. **Compare Excitation Techniques**: overlays all techniques. 8. **Export Results**: writes CSV/summary files to `results/array_gui_export/`.

**espar_gui**
1. Enter frequency, number of parasitic elements, radial distance, first-element azimuth, dipole length and radius; choose impedance model (MoM or imported file) and reactance type.
2. **Generate ESPAR Geometry** (builds the impedance matrix, shows geometry). 3. Enter the parasitic reactances (one value or N values) and press **Calculate Induced Currents**.
4. **Generate Radiation Pattern** (Cartesian, polar, 3-D plus metrics). 5. Set the desired beam direction, null directions and reactance limits, then **Optimize Beam Direction** (objective *direction*) or choose an objective and press **Run PSO / Run GA**; the reactances field is filled with the result.
6. **Compare Radiation Patterns** overlays everything computed so far; **Export Results** writes CSV/summary files to `results/espar_gui_export/`.

The GUI files only read inputs, call functions in `src/` and draw; the calculations can be used without them. Screenshots show the plot panels only (see section 11).

## 8. HFSS integration (not tested with real data)

**No real HFSS data has been used. The Touchstone/CSV import was verified only with files written by the test suite from the MoM matrix.** The procedure below is general HFSS practice and menu names vary between versions.

1. Model the driven dipole and the N parasitic dipoles (z-directed, same positions as the ESPAR geometry: parasitic element k at azimuth `startAngle + (k-1)*360/N`, counter-clockwise from +x, radius `r`) with a **lumped port in the feed gap of every dipole**, including the parasitic ones (the ESPAR loads `jX_n` are applied by this toolbox at those ports).
2. Surround the model with an air box / radiation boundary at least a quarter wavelength from the structure; solve at the design frequency (or a sweep that contains it).
3. **Port order must be: port 1 = driven element, ports 2..N+1 = parasitic elements in the order of the toolbox geometry.** Use the same real reference impedance for all ports.
4. Export the solution data as Touchstone (`.s7p` for seven ports, S-parameters, RI/MA/DB, e.g. File/Results > Export Network Data); or write a CSV with N rows of `re,im` pairs of the Z matrix.
5. Set `cfg.espar.model.source = 'imported'` and `cfg.espar.model.zFile = 'file.s7p'` (or use the GUI: impedance model *Imported matrix* and the file name). The nearest frequency to `f0` is used; a warning appears if it is more than 2 % away. The geometry fields must describe the same ring (the file must have `nPar + 1` ports).
6. Limits: the pattern then uses sinusoidal dipole currents (directivity close to MoM in the tested example, 0.1 dB for a loaded design and 1.2 dB for all parasitics shorted); efficiency, gain and realised gain are not reported; the toolbox does not read HFSS far-field data.

## 9. Example configurations

```matlab
% conventional: 10 elements with the spacing optimised (0.35 ... 0.8 lambda), null at 40 deg, PSO/GA on amplitudes and phases
setup_paths('conventional');  cfg = sample_configs('spacing');   run_project(cfg);
% custom excitation and three simultaneous beams
cfg = default_config();  N = cfg.array.N;
cfg.synth.custom_amp = cos(pi*((0:N-1)-(N-1)/2)/(N+1)).^2;
cfg.synth.custom_phase_deg = -360*0.5*sind(15)*((0:N-1)-(N-1)/2);        % beam at 15 deg
cfg.multibeam.angles_deg = [-30 0 30];  cfg.multibeam.taper = 'taylor';  run_project(cfg);

% ESPAR: default ring
setup_paths('all');  cfg = espar_default_config();  run_espar_project(cfg);
% five parasitic elements at 5.8 GHz with 8 discrete reactance states
cfg = espar_sample_configs('five');
% custom layout and limits
cfg = espar_default_config();  cfg.espar.geom.angles_deg = [0 72 144 216 288];  cfg.espar.loads.Xmin = -100;  cfg.espar.loads.Xmax = 100;
cfg.espar.opt.objective = 'null';  cfg.espar.null.angles_deg = 150;  cfg.espar.null.target_dB = -25;
model = espar_build_model(cfg);  res = espar_optimize(model, 'pso', 'null', 0);  disp(res.X.')
```

## 10. Validation

* Conventional (`run_validation_tests`, 91 checks): closed-form uniform array factor, exact FNBW/HPBW/first sidelobe, binomial `cos^(N-1)`, Chebyshev levels and 3-element closed form, Taylor within 1 dB, steering and squint laws, exact nulls, directivity `D = N` and two independent integrals, optimiser reproducibility/monotonicity/constraints, plus custom excitation, multi-beam (power normalisation, 3 dB loss, interaction), non-uniform positions (explicit sum, directivity), design tools and spacing optimisation (limits, constraints, target PSLL).
* ESPAR (`run_espar_validation_tests`, 77 checks, `tests/espar_validation_log.txt`): reciprocity, passivity, operator benchmark against the induced-EMF closed forms, **numeric comparison with NEC2** (Z12 5 %, Z11 5 %, ring matrix 5 % Frobenius, loaded-ring peak gain 0.3 dB, pattern rms 1.5 dB; observed 1.9 %, 3.7 %, 2.8 %, 0.12 dB, 0.7 dB),
  EMF with actual current, feed-gap convergence, power balance (far field vs `1/2 Re(I^H Z I)`, wire loss), circuit equation, two-port closed form, reflector/director behaviour, exact rotation symmetry, closed-form far field vs brute-force integration, isolated dipole (2.30 dBi vs ideal 2.15 dBi), Touchstone/CSV round trips, extreme reactances, invalid input, reproducibility, limits, discrete states, steering, nulls, directivity bound of the equal-count comparison.
* Tolerances were fixed from the observed spread between methods (NEC2's own Z12 changes by about 10 % between 11 and 81 segments) before the NEC tests were written, and were not changed afterwards. One earlier test that asserted a > 30 % difference between the closed form and the network Z12 was removed because the threshold had no justification (the actual difference is 19 % of |Z12|, 36 % of Re Z12). The spacing-optimisation pointing check uses the pointing tolerance plus one optimiser grid step because the constraint is evaluated on the coarse grid.
* Independence: both suites were also run with only their own application and the shared folder on the path (conventional 61 quick checks, ESPAR 63 quick checks).

## 11. Known limitations

* Thin-wire free-space model: no ground plane, feed network, balun, dielectric or supports; ideal lumped reactances. The MoM, like NEC2, depends on the feed model; absolute impedances are not validated against HFSS or measurements. Remaining deviations from NEC2 are listed in section 6.
* The horizontal-plane cut is used by all ESPAR objectives; directivity is the horizontal-plane maximum (equal to the 3-D maximum in the tested configurations).
* No matching network: directivity-optimal designs are mismatched (`|Gamma|` about 0.55).
* PSO and GA are stochastic; results depend on seed and budget (PSO local optimum in the ESPAR `sidelobe` objective). The weighted-sum cost is not a Pareto method. The 32-variable array problem with nulls and phases needs the warm start.
* Imported matrices: approximate pattern, no efficiency/gain; the import was verified only with synthetic files.
* Taylor weights are a sampled continuous-aperture design (about 0.1 dB from the design level for N = 16). Multi-beam superposition is not an optimised multi-beam synthesis.
* GUI images show the plot panels only: the headless Octave backend cannot draw widgets, so `examples/make_gui_screenshots.m` redraws the panels with the same plotting functions. The GUIs have not been used interactively.
* Radiation efficiency of a lossless model can read up to about 1.003 (numerical tolerance).

## 12. License and contributing

Released under the **MIT License**, see [`LICENSE`](LICENSE). Copyright (c) 2026 Harsh Shah.

The reference data in `tests/reference/*.csv` were generated with PyNEC (NEC2++) by `tests/reference/nec_reference.py`. PyNEC is not included in this repository and remains under its own license.

Contributions: open an issue first for larger changes; keep each application independent (shared code only in `src/shared`); add a validation test for every new function and run both suites (`run_validation_tests`, `run_espar_validation_tests`) before a pull request; report the Octave/MATLAB version used.

## 13. References

Details below were checked against bibliographic records found by web search; items that could not be fully confirmed are marked.

1. R. F. Harrington, *Field Computation by Moment Methods*, 1968 (later reprinted by IEEE Press, 1993). *Year and title confirmed; the original publisher (Macmillan) was not confirmed by the search.*
2. R. F. Harrington, "Reactively controlled directive arrays," *IEEE Trans. Antennas Propag.*, vol. 26, no. 3, pp. 390-395, May 1978, doi:10.1109/TAP.1978.1141852.
3. T. Ohira and K. Gyoda, "Electronically steerable passive array radiator antennas for low-cost analog adaptive beamforming," *2000 IEEE Int. Conf. Phased Array Systems and Technology*, Dana Point, CA, May 21-25, 2000, pp. 101-104. *Pages and venue taken from several citing documents; the IEEE record itself was not seen.*
4. K. Gyoda and T. Ohira, "Design of electronically steerable passive array radiator (ESPAR) antennas," *IEEE Antennas and Propagation Society Int. Symp.*, Salt Lake City, UT, July 16-21, 2000, vol. 2, pp. 922-925.
5. C. A. Balanis, *Antenna Theory: Analysis and Design*, 4th ed., John Wiley & Sons, Hoboken, NJ, 2016.
6. C. L. Dolph, "A current distribution for broadside arrays which optimizes the relationship between beam width and side-lobe level," *Proc. IRE*, vol. 34, no. 6, pp. 335-348, June 1946, doi:10.1109/JRPROC.1946.225956.
7. T. T. Taylor, "Design of line-source antennas for narrow beamwidth and low side lobes," *IRE Trans. Antennas Propag.*, vol. 3, no. 1, pp. 16-28, Jan. 1955, doi:10.1109/TPGAP.1955.5720407 *(DOI as listed on IEEE Xplore metadata found by search)*.
8. J. Kennedy and R. Eberhart, "Particle swarm optimization," *Proc. IEEE Int. Conf. Neural Networks (ICNN'95)*, Perth, Australia, vol. 4, pp. 1942-1948, 1995, doi:10.1109/ICNN.1995.488968.
9. Y. Shi and R. Eberhart, "A modified particle swarm optimizer," *Proc. IEEE Int. Conf. Evolutionary Computation*, 1998, pp. 69-73, doi:10.1109/ICEC.1998.699146.
10. G. H. Golub and J. H. Welsch, "Calculation of Gauss quadrature rules," *Math. Comp.*, vol. 23, no. 106, pp. 221-230, 1969, doi:10.1090/S0025-5718-69-99647-1.
11. G. J. Burke and A. J. Poggio, *Numerical Electromagnetics Code (NEC) - Method of Moments*, Lawrence Livermore Laboratory report UCID-18834, January 1981 (also NOSC Technical Document 116).
12. NEC2++ / PyNEC 2.4.1 (software used to generate `tests/reference/*.csv`). *Software only: the corresponding publication was not verified, so it is not cited as a paper.*

The software was developed with the assistance of an AI model (Claude, Anthropic); all numbers quoted here come from the executed code in this repository.
