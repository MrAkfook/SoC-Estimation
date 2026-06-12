# CENG386 Project Notes — Battery SoC Estimation Pipeline

**Cell:** CALCE INR 18650-20R (NMC, ~2.0 Ah) · **Tools:** MATLAB R2025b (Optimization Toolbox, Fuzzy Logic Toolbox) · **Last updated:** 2026-06-11

Pipeline so far: **data acquisition → 2nd-order Thevenin ECM identification → sliding-mode SoC observer (SMO) → capacity-robustness test → fuzzy SMO → GA-tuned fuzzy SMO → stress suite (noise/bias/Q/temperature).** Each stage's parameters feed the next. Report draft: `report/REPORT_DRAFT.md`.

---

## 1. Data acquisition (CALCE battery archive)

Downloaded all 26 INR 18650-20R datasets from https://calce.umd.edu/battery-data into `INR18650-20R/` (~190 MB of zips):

- **Initial capacity** (SP1, SP3) — full-discharge capacity reference
- **Low-current OCV** (SP1, SP3 × 0/25/45 °C) — C/20 sweep, *different logger format* (`Duration (sec) | Pgm step | mV | mA`), not used
- **Incremental OCV** (SP1, SP3 × 0/25/45 °C) — pulse-rest protocol, standard Arbin format, **used for the OCV–SoC table**
- **Dynamic profiles** (SP2: DST, FUDS, US06, BJDST × 0/25/45 °C) — DST used for fitting, FUDS for validation

25 °C working set unzipped to `Thevenin/data/`.

### Data gotchas (cost time; don't rediscover)
- **Dynamic-profile `.xls` files are actually OOXML (`.xlsx`) with a wrong extension** (magic bytes `PK..`). MATLAB's `readtable` rejects them by extension; `calce_read_channels.m` copies to a temp `.xlsx` automatically.
- Standard Arbin columns: `Test_Time(s)`, `Current(A)`, `Voltage(V)`, `Step_Index`, `Charge/Discharge_Capacity(Ah)`. Data may be split across multiple `Channel_*` sheets → concatenate, sort by time, dedupe.
- **Raw current is charge-positive / discharge-negative.** All models use discharge-positive → sign flipped on load.
- Sample roles: **SP20-2** ran the dynamic profiles; **SP20-1/SP20-3** ran OCV + capacity tests. No OCV test exists for SP20-2, so SP20-1's OCV curve is used as a proxy (same cell model).

---

## 2. Second-order Thevenin ECM identification (`extract_thevenin_params.m`)

**Model** (discrete, per-sample dt, I>0 = discharge):

```
V_t(k)   = OCV(SoC(k)) − R0·I(k) − V1(k) − V2(k)
V_i(k+1) = a_i·V_i(k) + R_i·(1−a_i)·I(k),   a_i = exp(−dt/τ_i),  τ_i = R_i·C_i
SoC(k+1) = SoC(k) − η·I(k)·dt/(3600·Q_Ah)
```

**Prerequisites built first:**
- `Q_Ah = 2.009 Ah` from the initial-capacity test (`calce_capacity.m` — max discharge throughput within one step).
- **OCV–SoC table** (`calce_build_ocv.m`): the Incremental-OCV test is ~10 % capacity 1 A discharge pulses each followed by a 2 h rest (cycles 1–10 down), then 10 % charge pulses + 2 h rests (cycles 10–18 up). End-of-rest voltages = relaxed OCV points per branch; **charge & discharge branches averaged** on a common grid to cancel hysteresis (~10–15 mV apart); pchip-interpolated, monotonicity enforced. Saved to `ocv_soc_25C.mat` (201 points, Qfull = 1.985 Ah).

**Profile trimming** (`calce_load_dynamic.m`): DST/FUDS files start with preconditioning (CC-CV full charge → 2 h rest → 1 A discharge to target SoC → 2 h rest). The dynamic portion = everything after the **last rest longer than 3000 s**; starts fully rested (V1=V2=0) at **SoC0 = 0.80** (verified: Coulomb counting lands at 0.004 ≈ empty at the 2.4 V cutoff).

**Fitting:** `lsqnonlin` over `p = [R0, R1, τ1, R2, τ2]` (NOT capacitances — mΩ + kF in one vector scales badly). Bounds keep the RC pairs distinct (τ1 ∈ [1,40] s, τ2 ∈ [40,2000] s). SoC reference fixed during the fit (computed once by Coulomb counting).

**Key decision — exclude the deep-discharge knee.** First full-profile fit gave RMSE 26 mV with a 633 mV spike, error concentrated entirely at SoC < 5 % (banded diagnosis: SoC > 0.10 → 8.7 mV; SoC 0–0.05 → 109 mV). A constant-parameter ECM physically cannot model the end-of-discharge cliff (resistance spikes, OCV near-vertical), and including it distorted parameters (τ2 pinned at its bound). Refit with `socFitMin = 0.05`:

| Parameter | Value | Sanity range | |
|---|---|---|---|
| R0 | 73.7 mΩ | 20–80 mΩ (18650) | ✓ |
| R1 / τ1 / C1 | 15.3 mΩ / 19.7 s / 1289 F | τ1 few–tens s | ✓ |
| R2 / τ2 / C2 | 17.3 mΩ / 415 s / 23 972 F | τ2 few hundred s | ✓ |

| Error (SoC ≥ 5 %) | RMSE | max |
|---|---|---|
| DST (training) | 10.15 mV | 62 mV |
| **FUDS (validation, frozen params)** | **9.64 mV** | 62 mV |
| DST whole profile (knee incl.) | 26.8 mV | 643 mV |

FUDS ≈ DST error → parameters generalise, no overfitting. No parameter at a bound.

**Outputs:** `thevenin_params_25C.mat/.json`, `ocv_soc_25C.mat/.png`, `thevenin_fit_25C.png`, `thevenin_fuds_25C.png`.

---

## 3. Sliding-mode SoC observer (`smo_soc_observer.m`)

**Structure:** observer states [SoC, V1, V2]; output V̂_t = OCV(SoC) − R0·I − V1 − V2; sliding surface **s = V_meas − V̂_t**.

**Design rationale:** the RC error dynamics are autonomously exponentially stable (poles −1/τ1, −1/τ2, driven by measured current) → no injection needed there. Only SoC (a pure integrator, no self-decay) gets the sliding correction:

```
SoĈ += L_soc · sat(s/ε) · dt        L_soc = 5e-3 /s,  ε = 5 mV (boundary layer vs chattering)
```

OCV(SoC) monotonic → sign(s) gives the correct push direction.

**Demo (FUDS 25 °C, deliberately wrong init 50 % vs true 80 %):**
- Settles to <2 % error in **57 s**; post-convergence (settled, SoC ≥ 5 %) RMSE **1.04 %**, V̂_t RMSE 1.65 mV.
- Open-loop Coulomb counting from the same wrong init stays 30 % off forever — that contrast is the point.
- Metric pitfall fixed along the way: settling time = *first entry* into the ±2 % band (last-crossing logic was inflated by the knee excursion to 11150 s; true settling ~57 s).

**Caveat (honesty):** the "reference" is Coulomb counting from the true SoC0 with the true Q — CALCE has no independent SoC ground truth. So results are convergence/consistency proofs, not absolute-accuracy certificates.

**Outputs:** `smo_result_25C.mat`, `smo_soc_25C.png`.

---

## 4. Capacity-mismatch robustness (`smo_capacity_test.m`)

Both estimators started from the **correct** init (isolates the capacity effect); observer given mis-scaled Q (±5 %, ±10 %); reference uses true Q.

| Q error | Open-loop RMSE / final | SMO RMSE / final |
|---|---|---|
| −10 % | 4.71 % / −0.5 % | **1.03 % / −0.5 %** |
| +10 % | 3.96 % / +7.3 % | **1.04 % / −0.5 %** |

SMO error is **invariant to ±10 % capacity error** (voltage feedback anchored to OCV absorbs the drift); open-loop fans out to 7–8 % as theory predicts. This matters because capacity error (aging/temperature) is the dominant real-world SoC failure mode. **Output:** `smo_capacity_25C.png`.

---

## 5. Fuzzy SMO (`smo_fuzzy_observer.m`) — uses Fuzzy Logic Toolbox

**Motivation:** one fixed gain must serve both reaching (wants large L) and sliding (wants small L). Fuzzy gain scheduling resolves the trade-off.

**Controller:** Mamdani FIS (`mamfis`), inputs **s** (normalised at 50 mV) and **low-pass-filtered ṡ** (normalised at 20 mV/s; raw diff too noisy — LPF `sf = 0.9·sf + 0.1·Δs/dt`), 5 triangular MFs each (NB…PB), **25-rule skew-diagonal table** (sign follows s; ṡ modulates: error growing → stronger, shrinking → weaker), centroid defuzz. Output u ∈ [−1,1] × `L_max = 2e-2 /s` replaces `L·sat(s/ε)`.

**Head-to-head (same wrong-init FUDS test):**

| Metric | Fixed-gain | Fuzzy |
|---|---|---|
| Settling | 57 s | **26 s** |
| Post-conv RMSE | 1.036 % | **1.019 %** |
| Chattering index | 0.264 % | **0.255 %** |
| Mean correction effort | 1.08 mSoC/s | **0.73 mSoC/s** |

Faster *and* cheaper, no extra chattering. The ~1 % RMSE floor is set by the ECM/OCV accuracy — controllers can only reach it faster, not beat it.

**Outputs:** `fuzzy_smo_25C.fis` (openable in `fuzzyLogicDesigner`), `smo_fuzzy_25C.png`, `fuzzy_surface_25C.png`, `smo_fuzzy_result_25C.mat`.

---

## 6. GA tuning of the fuzzy SMO (`ga_tune_fuzzy_smo.m`)

**GA:** hand-rolled (Global Optimization Toolbox NOT installed) — tournament-3 selection, BLX-0.4 blend crossover, decaying Gaussian mutation, 2-elite, pop 24 × 25 generations, seeded with the hand-tuned genome, `rng(1)`.

**Genome (6 genes):** inner-MF centres c_s, c_ds, c_u + scales s_scale, ds_scale, L_max. Rule base fixed.

**Methodology:** fitness `J = 0.02·t_settle + 2·RMSE% + 4·chat%` evaluated on **DST** wrong-init recovery; winner validated on **FUDS** (never seen by the GA) — same train/validate split as the ECM fit.

**Speed trick:** per candidate, evaluate the Mamdani surface ONCE on a 41×41 grid (one vectorised `evalfis`) → `griddedInterpolant` lookup in the observer loop. ~50× faster than per-sample `evalfis`; whole GA ≈ minutes.

**Result (FUDS validation):**

| Metric | Hand-tuned | GA-tuned |
|---|---|---|
| Settling | 26.3 s | 25.3 s |
| RMSE | 1.019 % | **0.961 %** |
| Max error | 3.40 % | **3.02 %** |
| Chattering | 0.254 % | **0.180 %** (−29 %) |
| Effort | 0.712 mSoC/s | **0.241 mSoC/s** (−66 %) |

Best genome: `c_s=0.522, c_ds=0.85, c_u=0.85, s_scale=86 mV, ds_scale=60 mV/s, L_max=0.0163 /s`. Interpretation: gentler inside the band where the ECM's own ±10 mV error lives (stops chasing model noise) and strongly **desensitised the ṡ input** (it reacted to load transients, not convergence dynamics). DST and FUDS improvements agree → real tuning, not overfitting.

**Open item:** `c_ds`, `c_u`, `ds_scale` landed **pinned at their upper bounds** — optimum likely lies further in the "less ṡ influence" direction; a second pass with widened bounds (or dropping ṡ entirely) may gain more.

**Outputs:** `ga_fuzzy_smo_25C.fis`, `ga_fuzzy_25C.png`, `ga_fuzzy_surface_25C.png`, `ga_fuzzy_result_25C.mat`.

---

## 7. Stress suite for the GA-tuned fuzzy SMO (`smo_stress_test.m`)

All scenarios start from the **wrong init (50 % vs true 80 %)**; comparator is an open-loop Coulomb counter fed the **same corrupted signals**. Reference = Coulomb counting with clean current and per-run effective capacity. `rng(2)` for reproducible noise.

**Effective capacity vs temperature** (from each run's 80 %→cutoff throughput): 25 °C 2.009 Ah, **0 °C 1.741 Ah (−13 %)**, 45 °C 2.099 Ah (+4 %) — at 0 °C the 25 °C model is wrong on capacity, OCV, *and* resistances simultaneously.

| Scenario (FUDS, wrong init) | SMO settle | SMO RMSE | OL counter |
|---|---|---|---|
| Ideal 25 °C (reference row) | 25 s | 0.96 % | never settles |
| A: V-noise 1/5/10 mV + I-noise 20 mA | 25–26 s | 0.97/0.98/**1.02 %** | never |
| B: I-bias ±50 mA | 25–26 s | 1.37/1.50 % | never (extra drift) |
| C: wrong Q ±10 % | 25 s | **0.96 %** (identical to ideal) | never |
| D: 0 °C data, 25 °C model | 31 s | **5.00 %** (noisy but bounded) | never |
| D: 45 °C data, 25 °C model | 25 s | 1.52 % | never |
| E: combined (+10 % Q, 5 mV noise, +50 mA bias) | 25 s | **1.38 %** | never |

**Readings:**
- **Noise immunity:** 10 mV voltage noise (≈ the ECM's own error magnitude) costs only 0.06 % RMSE — the boundary layer + GA's widened `s_scale` do their job.
- **Bias rejection:** a ±50 mA sensor offset (which alone drifts a counter by ~9 %/h) costs the SMO only ~0.4–0.5 %.
- **Capacity invariance** holds exactly even from a wrong init.
- **Temperature is the real weakness:** at 0 °C the estimate stays bounded (~5 % RMSE, tracking through the whole run) but visibly noisy — wrong R0 (cold resistance is much higher) makes the surface jumpy. Production use needs per-temperature parameter sets (data is already downloaded).
- The combined worst case barely differs from its worst single ingredient — errors don't compound, the feedback re-anchors each one.

**Metric pitfall fixed:** "final error" is taken at the last sample with reference SoC ≥ 5 % — at the very end both estimate and reference clamp to ~0, which would hide open-loop drift. Also: MATLAB anonymous functions capture variables **by value at definition** — an `add = @(...) [rows; ...]` accumulator silently discards prior rows; use direct `rows{end+1}` instead.

**Outputs:** `smo_stress_result_25C.mat`, `smo_stress_25C.png` (0 °C + combined worst-case traces).

> **Note (removed):** an EKF benchmark (`ekf_vs_smo.m`) was built and then removed from the project at the user's request — report, code, and results all deleted. It is intentionally not documented here.

---

## File inventory

Layout: `src/{data_io,model,observers}` (code) · `results/{params,figures,runs}` (outputs) · `report/` (draft) · `data/` (raw, gitignored). Scripts derive the project root from their own location, so the tree is relocatable.

| File | Role |
|---|---|
| `src/data_io/calce_read_channels.m` | Arbin workbook reader (multi-sheet concat, .xls-as-xlsx fix) |
| `src/data_io/calce_capacity.m` | Q_Ah from initial-capacity test |
| `src/data_io/calce_build_ocv.m` | OCV–SoC table from Incremental-OCV (branch averaging) |
| `src/data_io/calce_load_dynamic.m` | DST/FUDS loader (trim preconditioning, sign flip, per-sample dt) |
| `src/model/simulateVt.m` | Forward 2nd-order Thevenin simulation |
| `src/model/extract_thevenin_params.m` | ECM identification orchestrator (fit DST, validate FUDS) |
| `src/observers/smo_soc_observer.m` | Fixed-gain SMO + wrong-init demo |
| `src/observers/smo_capacity_test.m` | ±10 % capacity robustness sweep |
| `src/observers/smo_fuzzy_observer.m` | Fuzzy SMO (FLT) + benchmark vs fixed-gain |
| `src/observers/ga_tune_fuzzy_smo.m` | GA tuning of fuzzy SMO (train DST / validate FUDS) |
| `src/observers/smo_stress_test.m` | Stress suite: noise / bias / wrong-Q / temperature / combined |
| `results/params/thevenin_params_25C.mat/.json` | **The ECM parameter deliverable** |
| `results/params/ocv_soc_25C.mat` | **The OCV–SoC table deliverable** |
| `results/params/*.fis`, `ga_fuzzy_result_25C.mat` | Fuzzy systems + tuned genome (consumed by the stress script) |
| `results/figures/*.png` | All result figures |
| `results/runs/*.mat` | Regenerable benchmark dumps (gitignored) |

Each script is standalone: `matlab -batch "run('src/<group>/<script_name>.m')"` from the project root.

## Remaining / possible next steps
- Second GA pass with widened bounds (3 genes pinned), or ablation without the ṡ input.
- ~~Untested failure modes: temperature mismatch and sensor noise~~ → done (§7); temperature is the weak spot.
- **Repeat the ECM identification at 0 °C and 45 °C** (highest-value next step per §7 — scripts are parameterised; swap file paths + SoC0; 0 °C/45 °C FUDS already unzipped in `data/`).
- Port the observer to Simulink for code generation / real-time.
