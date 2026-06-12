# CENG386 — SoC Estimation for a Li-ion Cell (GA-Tuned Fuzzy SMO)

State-of-charge estimation pipeline for the CALCE **INR 18650-20R** (NMC, ~2 Ah) cell, built in MATLAB R2025b:

**2nd-order Thevenin ECM identification → sliding-mode observer → fuzzy gain scheduling → GA tuning → stress suite.**

## Layout

```
├── README.md
├── PROJECT_NOTES.md          # full methodology log: decisions, pitfalls, result tables
├── report/
│   └── REPORT_DRAFT.md       # course report draft
├── src/
│   ├── data_io/              # CALCE/Arbin readers: capacity, OCV table, profile loader
│   ├── model/                # Thevenin simulation + ECM identification
│   └── observers/            # SMO, fuzzy SMO, GA tuning, stress suite
├── results/
│   ├── params/               # deliverables: ECM params, OCV table, tuned fuzzy systems
│   ├── figures/              # all result figures (referenced by the report)
│   └── runs/                 # regenerable benchmark outputs (gitignored)
└── data/                     # raw CALCE files (gitignored, ~290 MB; see below)
```

## Key results (FUDS validation, 25 °C, wrong-init 50 % vs true 80 %)

| Estimator | Settling (<2 %) | Post-conv. SoC RMSE |
|---|---|---|
| Open-loop Coulomb counting | never | (30 % off forever) |
| Fixed-gain SMO | 57 s | 1.04 % |
| Fuzzy SMO | 26 s | 1.02 % |
| **GA-tuned fuzzy SMO** | 25 s | **0.96 %** |

The ECM fits DST at 10.2 mV RMSE and generalises to FUDS at 9.6 mV. The GA-fuzzy SMO is invariant to ±10 % capacity error and robust to sensor noise/bias; its one material weakness is temperature mismatch (5 % RMSE at 0 °C with the 25 °C model), which the analysis attributes to the model rather than the observer — see `PROJECT_NOTES.md` for the full discussion.

## Data (not in the repo)

Raw CALCE data is git-ignored. Download the INR 18650-20R datasets from
<https://calce.umd.edu/battery-data> and unzip into `data/`:
DST + FUDS (SP2, 25 °C; plus 0 °C/45 °C FUDS for the stress suite), Incremental OCV (SP1, 25 °C),
Initial capacity (SP1). Note: the dynamic-profile `.xls` files are actually OOXML —
`src/data_io/calce_read_channels.m` handles this automatically.

## Running

Each script is standalone (MATLAB R2025b + Optimization & Fuzzy Logic Toolboxes). Run order for a fresh clone:

```
matlab -batch "run('src/model/extract_thevenin_params.m')"     % 1. ECM identification -> results/params
matlab -batch "run('src/observers/smo_soc_observer.m')"        % 2. SMO wrong-init demo
matlab -batch "run('src/observers/smo_capacity_test.m')"       % 3. capacity robustness
matlab -batch "run('src/observers/smo_fuzzy_observer.m')"      % 4. fuzzy SMO benchmark
matlab -batch "run('src/observers/ga_tune_fuzzy_smo.m')"       % 5. GA tuning (rng(1), ~10 min)
matlab -batch "run('src/observers/smo_stress_test.m')"         % 6. stress suite (rng(2))
```

Steps 1 and 5 write the deliverables consumed by step 6 (`results/params/` ships pre-built in the repo, so step 6 also runs directly).
