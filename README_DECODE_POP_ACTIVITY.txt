# DecodeMxHat - Help Documentation

## SYNTAX
```matlab
[pop_resp_V1MT, vx, vy] = DecodeMxHat(pop_resp, param, sigma_r, sigma_t, K, max_iteration, logistic_slope, logistic_centre)
```

## DESCRIPTION
`DecodeMxHat` performs iterative competitive localization of neural population activity using a custom center-surround filtering approach. The algorithm enhances local activity peaks while suppressing diffuse background responses through recurrent processing with nonlinear transformations.

## INPUT ARGUMENTS

### `pop_resp` - Population Response Matrix
- **Type**: Double array
- **Size**: `[n_orient × n_vel]`
- **Description**: Neural population response matrix where rows represent orientation channels and columns represent velocity preferences
- **Units**: Arbitrary (firing rates, normalized responses, etc.)

### `param` - Parameter Structure
- **Type**: Structure
- **Required Fields**:
  - `param.n_orient`: Number of orientation channels (integer)
  - `param.pref_vel`: Preferred velocity values (vector)
  - `param.diff_c`: Differential contrast parameter (scalar)
  - `param.num_or_ch_pooled`: Number of orientation channels pooled (integer)
- **Description**: Contains grid and population parameters

### `sigma_r` - Velocity Scale Parameter
- **Type**: Double (scalar)
- **Range**: Positive values, typically 0.1 - 10
- **Description**: Controls spatial extent of center-surround filtering in velocity dimension
- **Effect**: Smaller values → more localized filtering; Larger values → broader filtering

### `sigma_t` - Orientation Scale Parameter  
- **Type**: Double (scalar)
- **Range**: Positive values, typically 0.1 - π/2
- **Description**: Controls spatial extent of center-surround filtering in orientation dimension
- **Effect**: Smaller values → more orientation-selective; Larger values → broader orientation tuning

### `K` - Inhibition Scale Factor
- **Type**: Double (scalar) 
- **Range**: K > 1, typically 1.5 - 5
- **Description**: Ratio of inhibitory to excitatory spatial spread
- **Effect**: 
  - K = 1.5: Strong lateral inhibition, winner-take-all behavior
  - K > 3: Gentle inhibition, preserves multiple peaks

### `max_iteration` - Maximum Iterations
- **Type**: Integer
- **Range**: 1 - 50, typically 5 - 15
- **Description**: Number of recurrent processing iterations
- **Effect**: More iterations → stronger localization and noise suppression

### `logistic_slope` - Logistic Function Slope
- **Type**: Double (scalar)
- **Range**: Positive values, typically 1 - 20
- **Description**: Steepness of logistic contrast enhancement
- **Effect**: Higher values → more aggressive thresholding

### `logistic_centre` - Logistic Function Center
- **Type**: Double (scalar, normalized)
- **Range**: 0 - 1, typically 0.1 - 0.5  
- **Description**: Threshold level for logistic function (as fraction of maximum)
- **Effect**: Lower values → more permissive thresholding

## OUTPUT ARGUMENTS

### `pop_resp_V1MT` - Processed Population Response
- **Type**: Double array
- **Size**: `[n_orient × n_vel × max_iteration]`
- **Description**: Population response after each iteration of processing
- **Usage**: `pop_resp_V1MT(:,:,end)` gives final processed response

### `vx` - Decoded X-Velocity Component
- **Type**: Double (scalar)
- **Description**: Center-of-mass velocity in x-direction from final processed response
- **Units**: Same as `param.pref_vel`

### `vy` - Decoded Y-Velocity Component  
- **Type**: Double (scalar)
- **Description**: Center-of-mass velocity in y-direction from final processed response
- **Units**: Same as `param.pref_vel`

## ALGORITHM DETAILS

### Processing Pipeline
1. **Distance Computation**: Creates 2D feature space distance matrix combining velocity and orientation
2. **Center-Surround Kernel**: Builds difference-of-Gaussians kernel with gentle inhibition
3. **Iterative Processing**: Applies recurrent competitive dynamics:
   - Hard thresholding (removes noise)
   - Logistic contrast enhancement  
   - Center-surround filtering
   - Mean normalization (prevents runaway)
4. **Population Vector Decoding**: Computes center-of-mass from final activity pattern

### Key Features
- **Multi-peak Preservation**: Maintains multiple activity centers unlike winner-take-all
- **Noise Robustness**: Iterative refinement suppresses noise while preserving signal
- **Biologically Plausible**: Mimics recurrent cortical center-surround dynamics
- **Tunable Competition**: Adjustable lateral inhibition strength

## TYPICAL PARAMETER VALUES

### For Motion Processing (MT/V1)
```matlab
sigma_r = 2.0;          % Velocity spatial scale
sigma_t = pi/8;         % Orientation spatial scale  
K = 2.5;                % Moderate inhibition
max_iteration = 10;     % Standard convergence
logistic_slope = 5;     % Moderate contrast
logistic_centre = 0.2;  % Low threshold
```

### For Fine Localization
```matlab
sigma_r = 1.0;          % Tighter spatial scale
K = 1.8;                % Stronger inhibition
max_iteration = 15;     % More iterations
logistic_slope = 10;    % Higher contrast
```

### For Noise Robustness
```matlab
sigma_r = 3.0;          % Broader spatial scale
K = 3.5;                % Gentler inhibition
logistic_centre = 0.3;  % Higher threshold
```

## EXAMPLE USAGE

```matlab
% Setup parameters
param.n_orient = 8;
param.pref_vel = -10:2:10;
param.diff_c = 0.1;
param.num_or_ch_pooled = 1;

% Generate sample population response
[vel_grid, ori_grid] = meshgrid(param.pref_vel, 0:pi/param.n_orient:pi-pi/param.n_orient);
pop_resp = exp(-((vel_grid-3).^2 + (ori_grid-pi/4).^2)/4) + 0.1*randn(size(vel_grid));

% Apply decoding
[processed_resp, vx, vy] = DecodeMxHat(pop_resp, param, 2.0, pi/8, 2.5, 10, 5, 0.2);

% Visualize results
figure;
subplot(1,2,1); imagesc(param.pref_vel, 1:param.n_orient, pop_resp);
title('Original Response'); xlabel('Velocity'); ylabel('Orientation Channel');
subplot(1,2,2); imagesc(param.pref_vel, 1:param.n_orient, processed_resp(:,:,end));
title('Processed Response'); xlabel('Velocity'); ylabel('Orientation Channel');
fprintf('Decoded velocity: (%.2f, %.2f)\n', vx, vy);
```

## TROUBLESHOOTING

### Common Issues

**Problem**: Decoded velocity is always (0,0)
- **Cause**: All activity suppressed during processing
- **Solution**: Increase `logistic_centre`, decrease `logistic_slope`, or increase `K`

**Problem**: Multiple spurious peaks in output
- **Cause**: Insufficient lateral inhibition
- **Solution**: Decrease `K`, increase `max_iteration`, or decrease `sigma_r`/`sigma_t`

**Problem**: Single dominant peak suppresses all others
- **Cause**: Excessive lateral inhibition
- **Solution**: Increase `K`, decrease `logistic_slope`, or increase `sigma_r`/`sigma_t`

**Problem**: Noisy, unstable output
- **Cause**: Processing parameters too aggressive
- **Solution**: Increase `sigma_r`/`sigma_t`, increase `logistic_centre`, decrease `max_iteration`

### Parameter Tuning Guidelines

1. **Start with moderate values** (see typical parameters above)
2. **Tune `K` first** to control competition strength
3. **Adjust spatial scales** (`sigma_r`, `sigma_t`) for desired localization
4. **Fine-tune logistic parameters** for noise handling
5. **Increase iterations** if convergence is slow

## REFERENCES

This algorithm implements competitive localization inspired by:
- Center-surround organization in visual cortex
- Mexican Hat filtering principles  
- Recurrent neural network dynamics
- Population vector decoding methods

## SEE ALSO
- Population vector decoding
- Center-surround filtering
- Competitive neural networks
- Motion processing in visual cortex