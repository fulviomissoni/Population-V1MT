# CHECKPOINT — Population-V1MT

Last organized: 2026-12-07, sensorimotor experiment in progress + open discrepancies logged in §4. Read this first to resume.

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
cd('<repo root>'); addpath FUNCTIONS   % ALWAYS run from repo root — see run rule below
param = config();
RunSimulations                 % heavy — writes SIMULATIONS/
PlotPerceptionResults          % figures for current perception results
addpath learning; sensorimotor_learning   % run BY NAME from repo root — heavy, writes SIMULATIONS/Sensorimotor/
```
**Run rule**: never `run('learning/sensorimotor_learning.m')` and never run a script while `cd`'d into a subfolder — `run` switches the current folder to the script's folder, so relative `addpath FUNCTIONS` and `config()` fail ("Unrecognized function or variable 'config'").

### Housekeeping notes
- `CheckSimulations.asv`, `dvs_animation.gif`, `untitled.png` still at repo root (OneDrive-locked) — move to `deprecated/` when possible.
- MATLAB available via `mcp_matlab` connector (`check_matlab_code`, `evaluate_matlab_code`, `run_matlab_file`) — used to validate syntax and the learning math.

---

## 4. Open discrepancies — earlier findings vs. current runs (TODO, added 2026-12-07)

Fresh no-noise plaid runs with the post-Dec-7 code (3 × 44 stimuli: σ_orient ∈ {0.25, 1, 10} at `norm_param=[1e-17,1]`, plus σ=10 and σ∈{0.25,1} at `[1,1]`; decoded with all 5 weight modes). Each item pairs the earlier remembered outcome with what the current code produces:

- [ ] **Contrast / threshold for type-II plaids.** Earlier: normalization raises the perceptual threshold across contrasts. Current: no-noise decode error is **flat** vs delta-contrast (0.005→0.95) in every config. The contrast effect should live in the **noisy-plaid block** (`norm_param=[1,1]`, `sigma_noise=.05`), whose saved `.mat`s predate the Dec-7 fixes. TODO: rerun 1–2 noise seeds, re-check.
- [ ] **`sigma_orient` / "normalize each channel for itself".** Earlier: low σ_o is best. Current: at near-linear norm, σ=0.25 is **worst** for direction (~79°), σ=1 best (~25°); at divisive norm σ hardly matters (~19–20° at all three). TODO: check in the noisy condition before concluding which pooling is "correct".
- [ ] **Weight mode 1 (velocity-aware, intersection-of-constraints) is best.** Confirmed in no-noise (modes 1/4 ≪ modes 2/5: ~19–25° vs 44–107°). TODO: confirm under noise.
- [ ] **Weights emerge from biologically-plausible learning.** Not yet: batch least squares fits the 18 training directions at 0.09°, but the delta-rule weights overfit — held-out angle error ~130° (worse than shuffled-motor ~100°), structural misalignment ~84° in both conditions. V1 patterns across directions are ~0.92 correlated after unit-norm. TODO: dense direction coverage + regularization (Oja/ridge); consider divisive norm for the learning stimuli.
- [ ] **Learnable normalization ("contingency teaches how to normalize").** Currently normalization is fixed in `config()`; the motor channel only supervises the 88×88 readout weights. TODO: make the pooling weights `w_o` (or `[a1,a2,sigma_orient]`) updateable by the motor error signal; add noise to the known velocity.
- [ ] **Explicit contingency metric.** Only contingent-vs-shuffled decode accuracy is measured. TODO: add MI/correlation between motor command and decoded velocity, graded shuffling (dose-response), and a sensory-only Hebbian control — so accuracy can be shown to track contingency strength, not just "movement present".
