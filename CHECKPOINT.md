# CHECKPOINT — Population-V1MT

Last organized: sensorimotor experiment in progress. Read this first to resume.

---

## 1. Context (the science)

MATLAB model of the V1→MT visual pathway responding to **plaid motion** (two
superimposed gratings). Three linked claims being tested:

1. **Perception**: divisive normalization in the V1 population shapes how well
   plaid velocity/direction is decoded. The knob is `sigma_orient` — the Gaussian
   sigma of the orientation pooling. Small σ ≈ one orientation channel; large σ
   ≈ all 8 pooled (the 8 channels tile the full 0–π range, so the pool is
   effectively a continuum between "one" and "all"). **`num_or_ch_pooled` is
   legacy/redundant — ignore it.**
2. **Weighting**: MT-like weights (`weightingfunctions.m`, 5 schemes) map V1
   component responses → MT pattern response; decoded by `DecodeMxHat`.
3. **Sensorimotor (in progress)**: a motor channel (efference copy of the true
   velocity) supervises learning of the V1→MT weights — testing whether active
   manipulation ("playing with the stimulus") helps, via sensorimotor contingencies.

## 2. Where to read how the code works

| Question | Read |
|----------|------|
| Full overview + layout | `README.md` |
| Parameters (single source of truth) | `config.m` — call `param = config()` |
| Run a simulation | `RunSimulations.m` (or `RunSimulationsTuningCurves.m`) |
| Decode saved results / make figures | `CheckSimulations.m`; presentation figures in `PlotPerceptionResults.m` |
| Core pipeline | `FUNCTIONS/motionPopV1MT.m` → `popFlowV1MT.m` → `filtGaborSpace2D.m` + `filtTime.m` |
| Stimulus generation | `FUNCTIONS/generate_plaid.m`, `initPlaidStimulus.m` (plain structs, **no class**) |
| Normalization (energy model) | `FUNCTIONS/popFlowV1MT.m`, local fn `populationV1MT` |
| MT weighting + decoding | `FUNCTIONS/weightingfunctions.m`, `getpopresponse.m`, `DecodeMxHat.m`, `decodingCM.m` |
| Sensorimotor learning | `learning/sensorimotor_learning.m` |
| DecodeMxHat algorithm docs | `README_DECODE_POP_ACTIVITY.txt` |
| Dead code | `deprecated/` — do not use |

**Data flow** (scripts chained via files, not calls):
`RunSimulations.m` → writes `SIMULATIONS/PlaidAnalysis/.../*.mat` → `CheckSimulations.m` / `PlotPerceptionResults.m` read them.

## 3. Important comments

### Bugs already fixed (do not reintroduce)
- `popFlowV1MT.m`: normalization now respects `param.norm_param = [a1,a2]`. If `a1 < 0`, percentile mode `a1 = prctile(S, -a1*100)`. (Was hardcoded `prctile(S,0.025)`, ignoring the param.)
- `DecodeMxHat.m`: `logistic_slope`/`logistic_centre` are now **active** in the iteration loop (were commented out).
- `decodingCM.m`: added `tt = tt + pi/2` so both decoders convert orientation→direction identically.
- `movingRDS_MS.m`: fixed swapped `VX/VY` and removed per-frame velocity doubling.
- `motionPopV1MT.m` (plaid_noise): `generate_plaid(stim(...))` (was undefined `II_plaid`); `vy_plaid` uses `sin` not `cos`.
- `weightingfunctions.m`: replaced magic `1:40`/`49:end` with logical `xx < 0` split. Returns 5 schemes in dim 3.
- `learning/sensorimotor_learning.m`: decode uses `G(1,:)'.*Y` (row/col broadcasting).

### Conventions
- All scripts start with `addpath FUNCTIONS` and `param = config()`.
- Orientation→motion direction conversion everywhere: `tt = tt + pi/2 + pi*(xx<0)`, `xx = abs(xx)`.
- `@plaid/` class was **deleted** — `generate_plaid` takes a plain struct.
- `sigma_orient` is the pool knob; `num_or_ch_pooled` is legacy.
- Decoding params grouped in a `dec` struct (K, logistic_slope, logistic_centre, max_iteration).
- **Stimulus structs are built only by factories** — `initPlaidStimulus.m` (plaids) and `makeRDSStimulus.m` (moving RDS); defaults live in `param.stim` from `config()`. Never hand-roll `stim.x = ...` in scripts. Plaid contrasts are in field `c` (2-vector), not `contrast`.
- `motionPopV1MT.m` validates required fields per stimulus type (`requiredFields`) — a missing field errors with a named list instead of "Unrecognized field name".

### Sensorimotor experiment status
- Design: scalar motor target `m`, target pattern `t_i = exp(-|g_i−m|²/2σ²)`, delta rule `Δw_i = η(t_i−y_i)c`, COM decode. Metrics logged over time: functional decode error, structural tuning misalignment, shuffled-motor contingency control.
- **Validated** (synthetic, in MATLAB): contingent motor → train decode error 0.37°→0.10°; shuffled motor → ~98° (no learning). Core math works.
- **Known caveat**: 88×88 W overfits with few training directions → poor held-out generalization. Use dense coverage (`n_dir = 18`). If train error ~0 but test error high, that's generalization, not a bug — add directions/speeds.
- Results save to `SIMULATIONS/Sensorimotor/`; `PlotPerceptionResults.m` plots them automatically.

### To run
```matlab
param = config();
RunSimulations                 % heavy — writes SIMULATIONS/
PlotPerceptionResults          % figures for current perception results
addpath FUNCTIONS; learning/sensorimotor_learning   % heavy — writes SIMULATIONS/Sensorimotor/
```

### Housekeeping notes
- `CheckSimulations.asv`, `dvs_animation.gif`, `untitled.png` still at repo root (OneDrive-locked) — move to `deprecated/` when possible.
- MATLAB available via `mcp_matlab` connector (`check_matlab_code`, `evaluate_matlab_code`, `run_matlab_file`) — used to validate syntax and the learning math.
