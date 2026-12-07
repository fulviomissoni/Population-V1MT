# Population-V1MT

A MATLAB package that simulates the distributed neural response of the V1→MT
visual pathway to **plaid motion stimuli** (two superimposed gratings moving
in different directions). The model implements a population of motion-energy
detectors with divisive normalization, and decodes the population activity to
estimate the perceived direction and speed of the plaid.

---

## How to run

```matlab
% In MATLAB, from this folder:
param = config();            % load centralized parameters
RunSimulations               % run simulations → saves .mat to SIMULATIONS/
CheckSimulations             % load results, decode, plot errors
```

Entry-point scripts are **run manually** — they do not call each other. They
are chained through the filesystem (`.mat` files in `SIMULATIONS/`).

| Script | Role |
|--------|------|
| `config.m` | Centralized parameter config. Call `param = config()` everywhere. |
| `RunSimulations.m` | **MAIN** — full simulation: clean plaids → noisy plaids (10 seeds) → moving RDS |
| `RunSimulationsTuningCurves.m` | **MAIN** — tuning-curve variant (velocity/orientation sweep) |
| `CheckSimulations.m` | **ANALYSIS** — loads saved sims, applies MT weights, decodes, plots angle/velocity error |
| `DataAnalysisPlaidSimulations_with_differentSeeds.m` | **ANALYSIS** — aggregates decoding across noise seeds |
| `PlotPerceptionResults.m` | **PRESENTATION** — figures for the perception results: weighting schemes, pool (sigma_orient) effect, weight-mode comparison; includes a sensorimotor placeholder panel |
| `debugDecodeMxHat.m` | Diagnostic tool for `DecodeMxHat` |

---

## Repository layout

```
Population-V1MT/
├── config.m                  ← centralized parameters (param = config())
├── RunSimulations.m          ← MAIN simulation pipeline
├── RunSimulationsTuningCurves.m
├── CheckSimulations.m        ← analysis: decode + plot
├── DataAnalysisPlaidSimulations_with_differentSeeds.m
├── debugDecodeMxHat.m
├── README.md                 ← this file
├── README_DECODE_POP_ACTIVITY.txt  ← DecodeMxHat algorithm docs
├── FUNCTIONS/                ← 25 reusable functions
│   ├── motionPopV1MT.m       ← top-level simulation driver
│   ├── popFlowV1MT.m         ← V1 filtering + normalization (energy model)
│   ├── filtGaborSpace2D.m    ← spatial Gabor filtering (8 orientations)
│   ├── filtSepGabor.m        ← spatial Gabor (16 orientations)
│   ├── filtTime.m            ← temporal filtering (gabor/exp_decay/adelson_bergen)
│   ├── conv2b.m              ← 2D convolution with border handling
│   ├── generate_plaid.m      ← analytic plaid stimulus (takes struct, no class)
│   ├── initPlaidStimulus.m   ← builds plaid parameter structs
│   ├── set_orient_pooling.m  ← Gaussian orientation pooling weights helper
│   ├── sinGrating.m          ← moving sine grating
│   ├── movingRDS_MS.m        ← moving random-dot stereogram
│   ├── randomDotMS.m / randMS.m
│   ├── weightingfunctions.m  ← 5 MT-like weighting schemes (sign-based split)
│   ├── getpopresponse.m      ← applies MT weights to V1 responses
│   ├── DecodeMxHat.m         ← iterative center-surround + logistic decoding
│   ├── decodingCM.m          ← center-of-mass decoding (consistent w/ DecodeMxHat)
│   ├── logistic.m            ← logistic function
│   ├── popresponse_tiled.m   ← tiled polar plot of population responses
│   ├── plotPopResponse.m / plotPlaidVectors.m / surfPolar.m
│   ├── fig2svg.m             ← figure → SVG export
│   ├── Weibull.m / PlotMeanStd.m / UIverlessthan.m / reportUI.m
├── learning/                 ← experimental Hebbian/Oja learning (14 scripts)
│   ├── test_hebbian_learning.m / test_hebbian_learning_corrected.m
│   ├── hebbian_oja_learning.m / Hebbian_Oja_competition.m
│   ├── simple_competetive_learning.m / Sager_Learning.m
│   ├── FREQUENCY_SENSITIVE_COMPETITIVE_LEARNING.m
│   ├── create_moving_RDS.m / extract_component_activities.m
│   ├── initialize_pattern_weights.m / compute_target_weights.m
│   ├── softmax.m / Diagnostic.m / plot_pattern_neuron_responses.m
│   ├── sensorimotor_learning.m   ← NEW: scalar motor teaching signal + delta rule,
│   │                               metrics logged over time + contingency control
│   │                               (saves to SIMULATIONS/Sensorimotor/)
├── FILTERS/                  ← .mat Gabor filter banks (4 files)
├── SIMULATIONS/              ← saved .mat results (104 files)
├── FIGs/                     ← output figures (34 files)
└── deprecated/               ← dead/old code (21 files, do not use)
    ├── oldUselessScripts/    ← 10 old scripts incl. Old_MainScript.m
    ├── claudequestion.m, dvs_animation_code.m, MT_weighting.m
    ├── plotTestedVelocitiesDirection.m
    └── hebbian_results_*.mat, hebbian_topk_*.mat, hebbian_fixed_*.mat
```

> Three files are still at the repo root because OneDrive has them locked:
> `CheckSimulations.asv`, `dvs_animation.gif`, `untitled.png`. Move them to
> `deprecated/` manually when possible.

---

## Simulation pipeline (data flow)

```
RunSimulations.m
  │
  ├─► config()                        centralized parameters
  ├─► initPlaidStimulus()             builds stim struct array
  │
  └─► motionPopV1MT(param, stim)
        │
        ├─► generate_plaid(stim)             analytic plaid movie
        │     (or movingRDS_MS for RDS)
        │
        └─► popFlowV1MT(image, param)
              ├─► filtGaborSpace2D()           spatial: 8 oriented 2D Gabor filters
              ├─► filtTime()                   temporal filters per velocity
              └─► populationV1MT()             energy model + divisive normalization
                    │                            normalization: C1 / (a1 + a2*pool)
                    │                            a1, a2 from param.norm_param
                    └─► output: e  [2 × n_orient × n_vel × n_stim]
  │
  └─► save totsim → SIMULATIONS/PlaidAnalysis/...

CheckSimulations.m
  │
  ├─► load totsim .mat
  ├─► weightingfunctions(xx, tt)    5 MT weighting matrices
  ├─► getpopresponse(W, e)           W × e → MT population response
  └─► DecodeMxHat(pop_resp, ...)     iterative Mexican-hat + logistic → (vx, vy)
        └─► plots: angle error & velocity error vs. contrast difference
```

---

## Parameters (`param = config()`)

| Field | Default | Description |
|-------|---------|-------------|
| `spat_freq` | `0.063` | Spatial frequency k0 [cycle/pix] |
| `n_orient` | `8` | Orientation channels (8 or 16) |
| `pref_vel` | `linspace(-1,1,11)*round(1/2/k0)` | Preferred velocities [pix/frame] |
| `temp_filt` | `'gabor'` | `'gabor'` / `'exp_decay'` / `'adelson_bergen'` |
| `spatial_filt` | `'FILTERS/New/Gt43B0.0210f0.063.mat'` | Gabor filter bank file |
| `samples` | `127` | Stimulus dimension [pix] |
| `filter_sample` | `43` | Filter size [pix] |
| `norm_param` | `[1e-17, 1]` | `[alpha1, alpha2]`: `C1/(a1 + a2*pool)`. If `alpha1 < 0`, percentile mode: `a1 = prctile(S, -alpha1*100)` |
| `sigma_pool` | `3` | Spatial pooling sigma |
| `num_or_ch_pooled` | `8` | Orientation channels pooled in normalization |
| `orient_weighting` | set by `set_orient_pooling()` | Gaussian pooling weights w_o |
| `sigma_orient` | `10` | Sigma of orientation pooling Gaussian |
| `diff_c` | `linspace(.005,.95,11)` | Contrast differences between gratings |
| `vplaid` | `6.4` | Plaid speed [pix/frame] |
| `truetheta` | `deg2rad(30)` | Plaid direction [rad] |

Override any field after `config()`, e.g. `param.diff_c = linspace(.25,.75,11);`

---

## Bugs fixed in this reorganization

| # | File | Bug | Fix |
|---|------|-----|-----|
| 1 | `FUNCTIONS/popFlowV1MT.m` | `param.norm_param` silently overwritten by hardcoded `prctile(S,0.025)` | `alpha1`/`alpha2` from param are now respected; `alpha1 < 0` = percentile mode |
| 2 | `FUNCTIONS/DecodeMxHat.m` | `logistic_slope`/`logistic_centre` accepted but never used | Logistic contrast enhancement now active in iteration loop |
| 3 | `FUNCTIONS/decodingCM.m` | Missing `tt = tt + pi/2` (inconsistent with DecodeMxHat) | Added — both decoders convert orientation→direction identically |
| 4 | `FUNCTIONS/movingRDS_MS.m` | `VY=velx; VX=vely` swapped; velocity doubled each frame | Swap fixed, erroneous accumulation removed |
| 5 | `FUNCTIONS/motionPopV1MT.m` | `generate_plaid(II_plaid{...})` used undefined variable; `vy_plaid` used `cos` not `sin` | `generate_plaid(stim(...))`; `sin` for vy |
| 6 | `FUNCTIONS/weightingfunctions.m` | Hardcoded `1:40`/`49:end` magic numbers (assumed 88 neurons) | Logical sign-based split (`xx < 0`) |

## Removed / deprecated

- **`@plaid/` class** — deleted; `generate_plaid()` takes plain structs directly
- **`FUNCTIONS/plot2svg.m`**, **`FUNCTIONS/MT_plasticity_learning.m`** — never referenced anywhere
- **`oldUselessScripts/`**, **`claudequestion.m`**, **`dvs_animation*`**, **`MT_weighting.m`** (fully commented), **`plotTestedVelocitiesDirection.m`**, old `.mat` learning snapshots → `deprecated/`
- **`Learning_Methods/`** → renamed `learning/`; duplicate/test variants (`deep_seek_corrected_test_hebbian.m`, `test_hebbian_learning_simpleversion.m`, `create_plaid_stimulus.m`, `create_moving_RDS_simple.m`) deleted
- **Duplicated parameter setup** in every top-level script → centralized in `config.m`
- **Duplicated orientation pooling code** → `FUNCTIONS/set_orient_pooling.m`

---

## Sensorimotor experiment (in progress)

`learning/sensorimotor_learning.m` tests whether a **motor channel** (efference
copy of the true stimulus velocity) can teach the V1→MT weights, vs. sensory-only.

```
sensory  c (88×1) = V1 component response ──► W (88×88) ──► y ──► COM decode (vx,vy)
motor    m = true (vx,vy) ──► target pattern t_i = exp(-|g_i - m|²/2σ²)
                                          └── delta rule:  Δw_i = η (t_i - y_i) c
```

Measured **over time** (every checkpoint epoch), saved to `SIMULATIONS/Sensorimotor/`:

1. **Functional** — angle & speed decode error on held-out stimuli
2. **Structural** — tuning misalignment of each neuron vs its assigned grid
3. **Contingency control** — same training with motor targets *shuffled* across stimuli

Validated core result (synthetic): contingent motor → decode error 0.37°→0.10°
over training; shuffled motor → stays ~98° (no contingency, no learning).
`PlotPerceptionResults.m` plots these curves in its sensorimotor panel once available.

Run: `addpath FUNCTIONS; learning/sensorimotor_learning`  (needs MATLAB; heavy —
computes the V1 response for each training stimulus once, then fast linear algebra).
