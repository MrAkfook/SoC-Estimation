# State-of-Charge Estimation for a Li-ion Cell via a GA-Tuned Fuzzy Sliding-Mode Observer

**CENG386 Project Report — DRAFT**
Yılmaz Gökçe · June 2026

> **Draft status:** content complete. Figures referenced from `results/figures/`. The LaTeX version (`report/report.tex`) is updated from this draft on demand and may lag it.

---

## Abstract

Accurate state-of-charge (SoC) estimation is the central task of a battery management system (BMS): SoC is not directly measurable and must be inferred from terminal voltage and current. This work builds a complete SoC-estimation pipeline for a commercial 18650 NMC cell (CALCE INR 18650-20R dataset). A second-order Thevenin equivalent-circuit model (ECM) is identified from a Dynamic Stress Test (DST) profile and validated on an independent FUDS profile (terminal-voltage RMSE 10.2 / 9.6 mV). A sliding-mode observer (SMO) built on this model recovers a deliberate 30 % initialisation error and tracks SoC to ~1 % RMSE. A Mamdani fuzzy gain-scheduler, subsequently tuned by a genetic algorithm (GA), halves the settling time and cuts correction effort by 66 % without added chattering. The estimator is then stress-tested against sensor noise, current bias, capacity mismatch, and temperature mismatch. It proves robust to all of these except temperature mismatch — notably, its SoC estimate is invariant to a ±10 % capacity error that drives open-loop Coulomb counting 7–8 % off — while remaining light enough for embedded use, with a single fuzzy lookup per sample and a bounded correction rate. The one material weakness, degradation when a 25 °C model is run at 0 °C, is traced to the equivalent-circuit model rather than the observer, identifying per-temperature model identification as the highest-value next step.

---

## Abbreviations

| Abbreviation | Meaning |
|---|---|
| BJDST | Beijing Dynamic Stress Test (drive-cycle profile) |
| BMS | Battery Management System |
| CALCE | Center for Advanced Life Cycle Engineering (University of Maryland) |
| CC-CV | Constant Current – Constant Voltage (charge protocol) |
| DST | Dynamic Stress Test (drive-cycle profile; used for fitting/tuning) |
| ECM | Equivalent-Circuit Model |
| FIS | Fuzzy Inference System |
| FUDS | Federal Urban Driving Schedule (drive-cycle profile; used for validation) |
| GA | Genetic Algorithm |
| MF | Membership Function |
| NB / NS / ZE / PS / PB | Negative Big / Negative Small / Zero / Positive Small / Positive Big (fuzzy linguistic terms) |
| NMC | Nickel-Manganese-Cobalt (Li-ion cathode chemistry) |
| OCV | Open-Circuit Voltage |
| RC | Resistor–Capacitor (network) |
| RMSE | Root-Mean-Square Error |
| SMO | Sliding-Mode Observer |
| SoC | State of Charge |
| US06 | US06 Supplemental Federal Test Procedure (drive-cycle profile) |
| ZOH | Zero-Order Hold (discretisation) |

---

## 1. Introduction

Lithium-ion cells dominate portable and automotive energy storage, but their usable state — the state of charge, the remaining fraction of extractable capacity — cannot be measured directly. The battery management system (BMS) must infer it from the two quantities a pack instrument actually provides: terminal voltage and current. The difficulty is that neither is individually sufficient. Terminal voltage under load is polluted by ohmic drops and slow polarisation transients that take minutes to relax, so it cannot simply be inverted through the OCV–SoC curve. Current integration (Coulomb counting),

SoC(t) = SoC(0) − (1/3600·Q) ∫ I dτ,

is exact in principle but open-loop in practice: it requires the true capacity Q (which drifts with ageing and temperature), an accurate current sensor (a constant bias integrates into unbounded drift), and the correct initial value (a wrong SoC(0) persists forever). Every practical estimator is therefore a fusion of the two information sources: Coulomb counting provides the fast dynamics, and the voltage channel — anchored to the monotonic OCV–SoC relationship — provides the absolute correction.

Model-based observers implement this fusion explicitly. A cell model predicts the terminal voltage from the estimated state; the prediction error drives a correction. This work uses a **sliding-mode observer** (SMO) [3], which applies a bounded switching action determined by the sign — and, with fuzzy scheduling, the magnitude and trend — of the voltage error. The SMO is attractive for an embedded BMS because it is computationally light and robust to bounded model uncertainty; the questions this project asks are how that robustness holds up on real data under realistic sensor and model perturbations, and how far a fuzzy, GA-tuned gain schedule can push its convergence speed and smoothness.

The work proceeds in four stages:

1. **Model identification (§3).** A second-order Thevenin ECM, including its OCV–SoC table and capacity, is identified for the CALCE INR 18650-20R cell from laboratory test data, with a strict train/validate split (fit on DST, validate on FUDS).
2. **Sliding-mode observer (§4).** A SMO injects a switching correction on the SoC channel driven by the terminal-voltage error; its structure is justified from the error dynamics of the model.
3. **Fuzzy gain scheduling and GA tuning (§5).** A Mamdani fuzzy controller replaces the fixed switching gain to resolve the reaching-vs-sliding gain compromise; a genetic algorithm tunes the controller geometry and scales under the same train/validate discipline.
4. **Stress testing (§6).** The estimator is evaluated under sensor noise, current bias, wrong capacity, and temperature mismatch, against an open-loop Coulomb counter fed the same corrupted signals.

All code is MATLAB (R2025b, Optimization + Fuzzy Logic Toolboxes); every script, parameter set, and figure referenced here is in the project repository, and every experiment is reproducible from fixed random seeds.

## 2. Dataset

The CALCE battery archive [2] provides the INR 18650-20R (NMC, 2.0 Ah nominal) test series, published with [1]. Three cell samples matter here: SP20-1 and SP20-3 ran characterisation tests, and SP20-2 ran dynamic drive-cycle profiles (DST, FUDS, US06, BJDST) at 0, 25, and 45 °C. The files used in this work:

| Test | Sample | Used for |
|---|---|---|
| Initial capacity | SP20-1 | Capacity Q = 2.009 Ah (max single-step discharge throughput) |
| Incremental OCV, 25 °C | SP20-1 | OCV–SoC table |
| DST, 25 °C, 80 % start | SP20-2 | ECM fitting; GA fitness |
| FUDS, 25 °C, 80 % start | SP20-2 | All validation and benchmarks |
| FUDS, 0 °C / 45 °C, 80 % start | SP20-2 | Temperature-mismatch stress tests |

**Incremental-OCV protocol.** From full charge, the cell is discharged in ~10 %-SoC pulses (1 A for ~719 s ≈ 0.1997 Ah) each followed by a ~2 h rest; from empty, the staircase is mirrored upward with charge pulses. The voltage at the end of each rest is a relaxed OCV point. The discharge and charge branches differ by ~10–15 mV (hysteresis); following the practice recommended for this dataset [1], they are averaged on a common SoC grid, pchip-interpolated to 201 points, and monotonicity is enforced. SoC for the table is normalised to the test's own full discharge throughput (1.985 Ah from 4.2 V to 2.5 V), so the table spans [0, 1] exactly (Fig. `ocv_soc_25C.png`).

**Dynamic-profile structure.** Each DST/FUDS file begins with preconditioning: CC-CV full charge, 2 h rest, a 1 A discharge that removes 20 % of capacity (landing at the 80 % start SoC), and a final 2 h rest. The dynamic portion is everything after that last long rest, so the cell starts fully relaxed — consistent with zero initial RC states in the model. Coulomb-counting the extracted dynamic portion of the DST run lands at SoC = 0.004 at the 2.4 V cutoff, confirming the start-SoC, capacity, and trimming are mutually consistent. Two conventions are normalised at load time: the logger records discharge current as negative, whereas all equations in this report take discharge as positive; and the logging interval is not uniform, so every discrete-time computation uses the recorded per-sample timestep Δt(k) rather than a nominal rate.

**Reference SoC and its limitation.** CALCE provides no independent SoC ground truth. Throughout this report the reference ("true") SoC is therefore Coulomb counting from the known start, with the measured capacity and the clean (uncorrupted) current. Every accuracy figure that follows is consequently a convergence/consistency demonstration against this baseline rather than an absolute-accuracy certificate — the relevant question it answers is whether a closed-loop estimator tracks a trusted open-loop integration despite a wrong initialisation, sensor corruption, or model mismatch. An estimator built on a materially wrong model would visibly diverge from this reference; as the later sections show, none does.

## 3. Second-Order Thevenin Model Identification

### 3.1 Model

The ECM consists of an SoC-dependent voltage source OCV(SoC), a series ohmic resistance R0, and two RC pairs (R1‖C1, R2‖C2) representing fast charge-transfer and slow diffusion polarisation — the second-order ("dual-polarisation") structure that comparative studies identify as the best accuracy/complexity trade-off for SoC estimation [4]. With discharge-positive current I and per-sample timestep Δt, the exact ZOH discretisation is:

```
V_t(k)   = OCV(SoC(k)) − R0·I(k) − V1(k) − V2(k)
V_i(k+1) = a_i·V_i(k) + R_i·(1−a_i)·I(k),     a_i = exp(−Δt(k)/τ_i),  τ_i = R_i·C_i
SoC(k+1) = SoC(k) − η·I(k)·Δt(k) / (3600·Q)
```

The exponential form is exact for piecewise-constant current regardless of the (non-uniform) sampling, which matters because the DST timestep varies.

### 3.2 Identification setup

Parameters are identified by nonlinear least squares (`lsqnonlin`, trust-region-reflective) on the DST profile, minimising the modelled-vs-measured terminal-voltage residual over the whole record. The SoC trajectory entering OCV(·) is computed once by Coulomb counting — it does not depend on the fitted parameters — and held fixed, which removes a needless source of coupling inside the optimisation loop.

| | R0 (Ω) | R1 (Ω) | τ1 (s) | R2 (Ω) | τ2 (s) |
|---|---|---|---|---|---|
| initial guess | 0.030 | 0.020 | 10 | 0.030 | 200 |
| lower bound | 1e-3 | 1e-4 | 1 | 1e-4 | 40 |
| upper bound | 0.200 | 0.200 | 40 | 0.200 | 2000 |

Three methodological choices proved decisive:

1. **Optimise over [R0, R1, τ1, R2, τ2], not capacitances.** Mixing milliohm resistances with kilofarad capacitances in one parameter vector scales badly and stalls the optimiser; C_i = τ_i/R_i is recovered afterward.
2. **Keep the RC pairs distinct** by disjoint τ bounds (τ1 ∈ [1, 40] s fast, τ2 ∈ [40, 2000] s slow); without separation the pairs collapse onto a single time constant and the second pair becomes redundant.
3. **Exclude the deep-discharge knee (SoC < 5 %).** The first full-profile fit returned RMSE 26.3 mV with a 633 mV spike. A per-SoC-band diagnosis located the damage precisely:

| SoC band | RMSE | max |
|---|---|---|
| > 0.10 | 8.7 mV | 30 mV |
| 0.05–0.10 | 28.0 mV | 54 mV |
| 0.00–0.05 | 109.4 mV | 633 mV |

A constant-parameter ECM physically cannot represent the end-of-discharge cliff — the internal resistance rises sharply and the OCV curve turns near-vertical below ~5 % SoC — and forcing it to try distorted every parameter (τ2 pinned at its bound). Refitting over SoC ≥ 5 % both restored accuracy and moved all parameters interior to their bounds. The exclusion is principled rather than cosmetic: the downstream observer operates in the same usable window, and the whole-profile error is still reported separately.

### 3.3 Results

| Parameter | Value | Plausible range (18650) |
|---|---|---|
| R0 | 73.7 mΩ | 20–80 mΩ |
| R1, τ1, C1 | 15.3 mΩ, 19.7 s, 1 289 F | τ1: seconds–tens of s |
| R2, τ2, C2 | 17.3 mΩ, 415 s, 23 972 F | τ2: hundreds of s |

| Terminal-voltage error (SoC ≥ 5 %) | RMSE | max |
|---|---|---|
| DST (training) | 10.15 mV | 62 mV |
| **FUDS (validation, parameters frozen)** | **9.64 mV** | 62 mV |
| DST whole profile (knee included) | 26.8 mV | 643 mV |

The validation error on FUDS — a profile with entirely different current dynamics — matches the training error, indicating the parameters generalise rather than overfit (Figs. `thevenin_fit_25C.png`, `thevenin_fuds_25C.png`). The two time constants are well separated (19.7 s vs 415 s) and no parameter sits at a bound.

## 4. Sliding-Mode SoC Observer

### 4.1 Structure and rationale

The observer replicates the ECM states x̂ = [SoĈ, V̂1, V̂2] and output V̂_t, and defines the sliding surface as the output error

s = V_t − V̂_t.

Writing the state errors e_SoC = SoC − SoĈ and e_i = V_i − V̂_i, two structural facts shape the design:

- **The RC error dynamics are autonomously stable.** Both model and observer drive their RC states with the same measured current, so the errors obey e_i(k+1) = a_i·e_i(k) — exponential decay with rates 1/τ1 and 1/τ2, no correction required.
- **The SoC error does not decay on its own.** SoC is a pure integrator; with the same measured current on both sides, e_SoC is constant in open loop. It is the one state that accumulates initialisation and drift error, and therefore the one channel that receives the sliding injection:

```
SoĈ(k+1) = SoĈ(k) − η·I·Δt/(3600·Q) + L·sat(s/ε)·Δt
```

Once the RC errors have decayed, s ≈ OCV(SoC) − OCV(SoĈ); because OCV(·) is strictly monotonic, sign(s) = sign(e_SoC), so the injection always pushes the estimate toward the true value, and the standard reaching condition s·ṡ < 0 [5] holds for any L > 0 large enough to dominate the Coulomb-counting drift rate. With a pure sign(·) injection the finite sampling period is itself the source of chattering: the correction cannot update until the next sample, so once s crosses zero the control keeps driving in the now-wrong direction for a full step Δt, overshoots the manifold, and reverses — producing a sustained zig-zag across s = 0 rather than a smooth slide along it. The boundary-layer saturation sat(·/ε) replaces sign(·) inside |s| < ε, making the correction proportional rather than bang-bang near the manifold and trading a small steady-state error band for chattering suppression. This is why ε must be calibrated to the model's own error magnitude: too narrow and the discrete overshoot returns, too wide and genuine SoC errors go under-corrected. Baseline gains: L = 5×10⁻³ s⁻¹, ε = 5 mV (within the band, the voltage error is as likely model artefact as genuine SoC error and should not be chased at full gain).

### 4.2 Evaluation metrics

Used consistently for every estimator and scenario in this report:

- **Settling time** — first entry of the SoC error into the ±2 % band (first-entry, not last-crossing: a late excursion at the knee must not masquerade as slow convergence).
- **Post-convergence RMSE / max** — over samples after settling with reference SoC ≥ 5 % (the ECM-valid window).
- **Chattering index** — RMS of the high-frequency component of the estimate, computed as the residual of a 21-sample moving average, in % SoC.
- **Final error** — taken at the last sample with reference SoC ≥ 5 %; at the very end both estimate and reference clamp to ~0, which would otherwise hide drift.

### 4.3 Baseline performance

On FUDS (25 °C) with a deliberately wrong initial SoC (50 % vs true 80 %): the observer settles in **57 s** and tracks with **1.04 % RMSE** thereafter (terminal-voltage RMSE 1.65 mV), while an open-loop Coulomb counter started from the same wrong value remains 30 % off for the entire run (Fig. `smo_soc_25C.png`). The contrast is the entire argument for closed-loop estimation.

A dedicated capacity-robustness sweep (both estimators started from the *correct* init, isolating the capacity effect; observer given mis-scaled Q) shows the anchoring property:

| Q error | Open-loop RMSE / final | SMO RMSE / final |
|---|---|---|
| −10 % | 4.71 % / −0.5 % | **1.03 % / −0.5 %** |
| −5 % | 2.28 % / −0.5 % | 1.03 % / −0.5 % |
| +5 % | 2.07 % / +3.8 % | 1.04 % / −0.5 % |
| +10 % | 3.96 % / +7.3 % | **1.04 % / −0.5 %** |

The SMO error is invariant to ±10 % capacity error — the voltage feedback, anchored to OCV, absorbs the drift — while the open-loop counter fans out to 7–8 % exactly as theory predicts (Fig. `smo_capacity_25C.png`). This matters because capacity error from ageing and temperature is the dominant real-world failure mode of fuel gauges.

## 5. Fuzzy Gain Scheduling and GA Tuning

### 5.1 The gain compromise

A fixed L must serve two regimes with opposite demands. During *reaching* (large |s|, e.g. after a bad initialisation) a large gain shortens convergence; during *sliding* (|s| inside the model-error band) a large gain amplifies noise into chattering. The boundary layer softens but does not resolve this: one (L, ε) pair is still a single compromise point.

### 5.2 Fuzzy controller

A Mamdani FIS [6] replaces L·sat(s/ε) with L_max·u(s, ṡ):

- **Inputs:** the surface s (normalised at 50 mV) and its low-pass-filtered trend ṡ (normalised at 20 mV/s; the raw difference quotient is too noisy, so ṡ_f ← 0.9·ṡ_f + 0.1·Δs/Δt).
- **MFs:** five triangular MFs per variable (NB, NS, ZE, PS, PB) with centres at −1, −c, 0, c, 1 and feet at neighbouring centres.
- **Rule base** (25 rules, skew-diagonal; output sign follows s, ṡ modulates intensity):

| s \ ṡ | NB | NS | ZE | PS | PB |
|---|---|---|---|---|---|
| **NB** | NB | NB | NB | NS | NS |
| **NS** | NB | NS | NS | NS | ZE |
| **ZE** | NS | ZE | ZE | ZE | PS |
| **PS** | ZE | PS | PS | PS | PB |
| **PB** | PS | PS | PB | PB | PB |

The logic: error large and growing → full push; large but already shrinking → moderate push (prevents overshoot); small → near-zero correction (no chattering). The fired rules are aggregated by min–max inference into an output membership μ(z), reduced to a crisp value by the centroid (centre-of-area) rule

$$u = \frac{\int_{-1}^{1} z\,\mu(z)\,dz}{\int_{-1}^{1} \mu(z)\,dz} \in [-1, 1].$$

No α-cut thresholding is applied, so every one of the 25 rules contributes to each output. The result is scaled by L_max = 2×10⁻² s⁻¹ — four times the fixed gain, safe because the surface applies it only far from the sliding manifold (Fig. `fuzzy_surface_25C.png`).

Against the fixed-gain SMO on the identical wrong-init test: settling **57 → 26 s**, RMSE 1.04 → 1.02 %, mean correction effort −33 %, chattering unchanged (Fig. `smo_fuzzy_25C.png`).

### 5.3 Genetic-algorithm tuning

Six controller parameters — the three inner-MF centres (c_s, c_ṡ, c_u) and the three scales (s_scale, ṡ_scale, L_max) — were tuned by a GA [7]; the rule base stayed fixed. The GA is hand-rolled (the Global Optimization Toolbox is not installed): population 24, 25 generations, tournament-3 selection, BLX-0.4 blend crossover, Gaussian mutation with a 0.95^gen decaying step, 2-member elitism, seeded with the hand-tuned genome, fixed seed (rng 1). The operators are chosen for a continuous, real-valued genome. BLX-0.4 samples each child gene from an interval spanning the two parents' values and extending a fraction (0.4 of their spread) beyond each end, so it interpolates between good solutions *and* explores just outside them along the continuum — unlike uniform or single-point crossover, which only recombine existing coordinate values and so can never reach an MF centre or scale that lies between two parents. That matters here because the genome is pure geometry (membership-function centres and input/output scales), where intermediate values are physically meaningful and the optimum need not coincide with any sampled point. The decaying Gaussian mutation complements this with shrinking local refinement as the population converges.

**Fitness** J = 0.02·t_settle [s] + 2·RMSE [%] + 4·chattering [%], evaluated on the **DST** wrong-init recovery; the winner is validated on **FUDS**, which the GA never sees — the same train/validate discipline as the model fit. An implementation point that made the search practical: each candidate's control surface is evaluated once on a 41×41 grid (a single vectorised FIS call) and used as a bilinear lookup inside the simulation loop, ~50× faster than per-sample fuzzy inference with no measurable loss. The GA converged from J = 3.62 to 3.41, with the last improvement at generation 17.

| Metric (FUDS validation) | Hand-tuned | GA-tuned |
|---|---|---|
| Settling time | 26.3 s | 25.3 s |
| Post-convergence RMSE | 1.019 % | **0.961 %** |
| Max error | 3.40 % | **3.02 %** |
| Chattering index | 0.254 % | **0.180 %** (−29 %) |
| Mean correction effort | 0.712 mSoC/s | **0.241 mSoC/s** (−66 %) |

| Genome | c_s | c_ṡ | c_u | s_scale | ṡ_scale | L_max |
|---|---|---|---|---|---|---|
| hand-tuned | 0.50 | 0.50 | 0.50 | 50 mV | 20 mV/s | 0.020 /s |
| GA-tuned | 0.522 | 0.85* | 0.85* | 86 mV | 60 mV/s* | 0.0163 /s |

(* = at the search bound.) The GA's changes are interpretable: it widened the surface normalisation so the controller is gentler inside the band where the ECM's own ±10 mV error lives (it learned not to chase model noise — this is where the effort and chattering savings come from), and it strongly desensitised the ṡ input, which was reacting to load transients rather than convergence dynamics. Train and validation metrics improved together, indicating genuine tuning rather than overfitting (Figs. `ga_fuzzy_25C.png`, `ga_fuzzy_surface_25C.png`). Three genes ended pinned at their bounds. Two of them (c_ṡ and ṡ_scale) both act to suppress the ṡ channel — widening its dead zone and shrinking its normalised magnitude — so the optimiser was evidently driving toward muting the trend input altogether, consistent with ṡ carrying more load-transient noise than genuine convergence information; the third (c_u) widens the output-MF spacing, sharpening the mid-range correction. Because the ṡ-related genes sit against the bound that minimises their effect, the true optimum likely lies beyond it — which both motivates a second pass with wider bounds and suggests the ṡ input could be dropped entirely (the ablation listed under Future work).

## 6. Stress Testing

All scenarios start from the wrong 50 % init; the comparator open-loop counter receives the same corrupted signals, so every row shows what the voltage feedback buys. Reference SoC uses clean current and the per-run effective capacity; noise realisations use a fixed seed (rng 2). The effective capacity shifts strongly with temperature — derived from each run's own 80 %→cutoff throughput: 25 °C 2.009 Ah, **0 °C 1.741 Ah (−13 %)**, 45 °C 2.099 Ah (+4 %) — so at 0 °C the 25 °C model is simultaneously wrong in capacity, OCV, and resistance.

| Scenario (FUDS, wrong init) | GA-fuzzy SMO settle / RMSE / final | Open-loop counter |
|---|---|---|
| Ideal 25 °C (reference row) | 25 s / 0.96 % / 3.0 % | never settles |
| A: V-noise 1 mV + I-noise 20 mA | 25 s / 0.97 % / 3.0 % | never |
| A: V-noise 5 mV + I-noise 20 mA | 26 s / 0.98 % / 3.1 % | never |
| A: V-noise 10 mV + I-noise 20 mA | 26 s / 1.02 % / 3.2 % | never |
| B: I-bias +50 mA | 25 s / 1.37 % / 3.4 % | never (adds ~9 %/h drift) |
| B: I-bias −50 mA | 26 s / 1.50 % / 2.7 % | never |
| C: wrong Q −10 % | 25 s / 0.96 % / 3.0 % | never |
| C: wrong Q +10 % | 25 s / 0.96 % / 3.0 % | never |
| D: 0 °C data, 25 °C model | 31 s / **5.00 %** / 4.7 % | never |
| D: 45 °C data, 25 °C model | 25 s / 1.52 % / 1.5 % | never |
| E: combined (+10 % Q, 5 mV noise, +50 mA bias) | 25 s / 1.38 % / 3.4 % | never |

Four observations:

1. **Noise immunity.** Voltage noise at the level of the model's own error (10 mV) costs only 0.06 % RMSE — the boundary layer and the GA's widened s_scale absorb it by design.
2. **Bias rejection.** A ±50 mA current-sensor offset — which alone drifts a pure counter by roughly 9 % SoC per hour — costs the SMO only ~0.4–0.5 %: the integrated bias is continuously cancelled by the OCV anchor.
3. **Errors do not compound.** The combined worst case (wrong capacity + noise + bias) barely exceeds its worst single ingredient, because the feedback re-anchors each error source independently rather than letting them accumulate.
4. **Temperature is the one genuine weakness.** At 0 °C the estimate stays bounded and keeps tracking (5 % RMSE), but visibly degrades: the cold cell's much higher resistance makes the model's voltage prediction wrong in a way the 25 °C-tuned gains keep chasing (Fig. `smo_stress_25C.png`). The remedy is per-temperature parameter sets, not a different observer.

## 7. Discussion

Three broader lessons emerge from the pipeline as a whole.

**The model is the floor.** Each observer variant in this work — fixed-gain, fuzzy, and GA-tuned fuzzy — bottoms out at roughly the same ~1 % accuracy floor at 25 °C, set by the ECM and OCV-table quality, and all degrade most at 0 °C where the model is wrong. Controller sophistication (fuzzy scheduling, GA tuning) bought speed and efficiency, not accuracy beyond the model. The single largest accuracy lever identified in this project is therefore not the observer at all but per-temperature model identification.

**Validation discipline pays.** The two train/validate splits (ECM: fit DST → validate FUDS; GA: fitness on DST → validate on FUDS) are what license the claims in this report. In both cases training and validation metrics moved together; without the splits, neither the model's 9.6 mV nor the GA's gains would be distinguishable from overfitting.

**An honest baseline, and honest limits.** The comparator throughout is open-loop Coulomb counting fed the same corrupted signals — a deliberately demanding contrast, because it isolates exactly what the voltage feedback adds. Against it the SMO's value is unambiguous: it recovers from a wrong initial SoC, rejects current-sensor bias, and is invariant to capacity error, none of which open-loop counting can do. What the comparison does *not* establish is statistical optimality; the estimator's strengths here are robustness, bounded correction, and simplicity, and the ~1 % floor it reaches is set by the model, not the observer.

**Threats to validity.** The SoC reference is Coulomb counting with clean current (no independent ground truth exists in the dataset); results are for a single cell sample at three temperatures, without ageing; the OCV table comes from a sibling cell (SP20-1) rather than the profiled cell (SP20-2); and the deep-discharge region (SoC < 5 %) is excluded throughout, consistent with the model's validity but a real limitation for full-depth applications.

## 8. Conclusions

1. A second-order Thevenin ECM identified from DST data generalises to an unseen FUDS profile at the ~10 mV level, provided the optimisation uses time-constant parameterisation, enforced RC-scale separation, and excludes the physically unmodelable deep-discharge knee.
2. A sliding-mode observer on this model turns open-loop Coulomb counting into a closed-loop estimator that recovers a 30 % initialisation error in under a minute and is invariant to ±10 % capacity error — the dominant real-world failure mode of fuel-gauge systems.
3. Fuzzy gain scheduling, tuned by a GA under a train/validate discipline, removes the reaching/sliding gain compromise: equal accuracy, half the settling time, one-third the correction effort, with interpretable tuned parameters.
4. The estimator is robust to sensor noise and current bias as well, leaving a single material weakness — temperature mismatch — which the analysis attributes to the model, not the observer. The largest identified accuracy lever is therefore per-temperature model identification, not estimator sophistication.

### Future work

Each direction below addresses a specific shortcoming identified in this work, ordered by expected impact.

**1. Per-temperature model identification and gain scheduling.** The 0 °C scenario is the only one where the estimator degrades materially (5 % RMSE), and §7 traced this to the model, not the observer. The identification pipeline is already parameterised by temperature, and the 0/45 °C characterisation data (incremental OCV, capacity) is already downloaded; the work is to fit parameter sets at 0 and 45 °C and interpolate {R0, R1, τ1, R2, τ2, Q, OCV(·)} over cell temperature at runtime. The measured effective capacities (1.741 / 2.009 / 2.099 Ah at 0/25/45 °C) already quantify how steep the Q(T) dependence is. This single change is expected to collapse the 0 °C row toward the ~1 % floor seen at 25 °C.

**2. Online capacity adaptation.** The stress tests show the SMO holds SoC accuracy under a ±10 % capacity error, but it does not itself *estimate* the capacity — so a fuel gauge built on it would still mis-report remaining range as the cell ages. A slow outer loop could close this: use the SMO's OCV anchoring to estimate Q online (e.g., from the accumulated Ah between two well-separated rested-OCV fixes) and feed the corrected Q back into the Coulomb-counting term. The stress suite built here gives the validation harness for free.

**3. Accuracy-only GA retune and controller ablations.** Two loose ends from §5: (i) the GA optimised a composite cost (settling + RMSE + chattering + effort), so a little more steady-state accuracy may be recoverable with an RMSE-only fitness — re-running the GA costs minutes; (ii) three genes ended pinned at their search bounds, all in the direction of *less* ṡ influence, so the bounds should be widened and a full ṡ-ablation (a 1-input fuzzy controller on s alone) included as a candidate. If the ablation matches the 2-input controller, the simpler design wins by default.

**4. Adaptive boundary layer from innovation statistics.** The 0 °C degradation comes from the fuzzy SMO chasing persistent model error at full bandwidth because its s_scale was tuned to the 25 °C error level. A cheap, model-agnostic remedy worth testing: scale s_scale (and/or L_max) online from a running estimate of the innovation magnitude — when the voltage error is persistently large relative to its short-term variance, treat it as model bias and widen the band (correct less aggressively) rather than chase it.

**5. Extending the valid window into the knee.** The SoC < 5 % region is excluded throughout, which is principled for the constant-parameter ECM but a real limitation for full-depth applications. Candidate fixes: an SoC-dependent ohmic resistance R0(SoC) fitted over the knee, or a local low-SoC model blended in below ~10 %. The banded-error table in §3.2 provides the acceptance test: the fix should bring the 0–5 % band toward the ~10 mV level without disturbing the rest.

**6. Broader validation.** All conclusions rest on one cell sample, one validation profile per claim, and no ageing. The downloaded archive already contains the unused US06 and BJDST profiles (additional unseen-profile validations), the 50 %-start DST/FUDS runs (different SoC windows), and the SP20-3 sibling cell (cell-to-cell variation, and a check on the SP20-1-proxy OCV caveat from §7). Hysteresis, averaged away in the OCV table, could be modelled explicitly with a one-state hysteresis model and its benefit measured against the same suite.

**7. Real-time port.** The estimator is well-positioned for embedded deployment: the GA-tuned controller already runs as a 41×41 bilinear lookup (no fuzzy inference at runtime), the observer is three states with no matrix algebra, and all gains are fixed. A Simulink port with code generation, fixed-point analysis of the OCV/surface tables, and a hardware-in-the-loop run against the CALCE profiles would complete the path from dataset to BMS firmware.

---

## References

[1] F. Zheng, Y. Xing, J. Jiang, B. Sun, J. Kim, and M. Pecht, "Influence of different open circuit voltage tests on state of charge online estimation for lithium-ion batteries," *Applied Energy*, vol. 183, pp. 513–525, 2016. (Publication accompanying the CALCE INR 18650-20R dataset.)

[2] CALCE Battery Research Group, "Battery data," Center for Advanced Life Cycle Engineering, University of Maryland. [Online]. Available: https://calce.umd.edu/battery-data (accessed June 2026).

[3] I.-S. Kim, "The novel state of charge estimation method for lithium battery using sliding mode observer," *Journal of Power Sources*, vol. 163, no. 1, pp. 584–590, 2006.

[4] H. He, R. Xiong, and J. Fan, "Evaluation of lithium-ion battery equivalent circuit models for state of charge estimation by an experimental approach," *Energies*, vol. 4, no. 4, pp. 582–598, 2011.

[5] J.-J. E. Slotine and W. Li, *Applied Nonlinear Control*. Englewood Cliffs, NJ: Prentice-Hall, 1991, ch. 7 (Sliding Control), pp. 276–310; the reaching condition s·ṡ < 0 and boundary-layer design are in Secs. 7.1–7.2.

[6] E. H. Mamdani and S. Assilian, "An experiment in linguistic synthesis with a fuzzy logic controller," *International Journal of Man-Machine Studies*, vol. 7, no. 1, pp. 1–13, 1975.

[7] D. E. Goldberg, *Genetic Algorithms in Search, Optimization and Machine Learning*. Reading, MA: Addison-Wesley, 1989, ch. 1–3, pp. 1–145 (representation, selection, crossover, and mutation).

*(Formatted IEEE-style; adjust to the course's required style if it differs.)*

## Appendix A — Reproducibility

All scripts run standalone in MATLAB R2025b from the repository root: `src/model/extract_thevenin_params.m`, then `src/observers/{smo_soc_observer, smo_capacity_test, smo_fuzzy_observer, ga_tune_fuzzy_smo (rng 1), smo_stress_test (rng 2)}.m`. Identified parameters: `results/params/thevenin_params_25C.{mat,json}`; OCV table: `results/params/ocv_soc_25C.mat`; fuzzy systems: `results/params/{fuzzy_smo_25C, ga_fuzzy_smo_25C}.fis`. Full methodology log: `PROJECT_NOTES.md`.
