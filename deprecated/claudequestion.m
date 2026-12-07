% DIAGNOSTIC: What do your neurons actually encode?
% Run this to understand the orientation vs direction issue

% Your param_neweters
param_new.n_orient = 8;
param_new.pref_vel = linspace(-8, 8, 11);  % Adjust to match your actual range

theta_cell_OUT = 0:pi/param_new.n_orient:pi-pi/param_new.n_orient;
[xx, tt] = meshgrid(param_new.pref_vel, theta_cell_OUT);

% Setup as in your code
tt_original = tt;
tt = tt + pi*(xx<0);
xx_abs = abs(xx);

fprintf('=== NEURON ENCODING DIAGNOSTIC ===\n\n');

% Example: Find what neuron at row=6, col=1 represents
test_row = 6;  % Where you see peak (≈120° in heatmap)
test_col = 1;  % First column (most negative velocity)

fprintf('Peak activity location:\n');
fprintf('  Row %d: orientation index = %.1f°\n', test_row, rad2deg(theta_cell_OUT(test_row)));
fprintf('  Col %d: velocity = %.2f\n', test_col, param_new.pref_vel(test_col));

% What direction does this neuron encode?
if param_new.pref_vel(test_col) < 0
    fprintf('\n  Velocity is NEGATIVE\n');
    fprintf('  Original orientation: %.1f°\n', rad2deg(tt_original(test_row, test_col)));
    fprintf('  After adding π: %.1f°\n', rad2deg(tt(test_row, test_col)));
else
    fprintf('\n  Velocity is POSITIVE\n');
    fprintf('  Direction: %.1f°\n', rad2deg(tt(test_row, test_col)));
end

% Test both interpretations
dir_as_motion = tt(test_row, test_col);
dir_as_orientation = tt(test_row, test_col) + pi/2;  % If neurons encode orientation

fprintf('\n=== INTERPRETATION 1: Neurons encode MOTION DIRECTION ===\n');
fprintf('  This neuron prefers motion at: %.1f°\n', rad2deg(dir_as_motion));
fprintf('  Velocity components: vx=%.2f, vy=%.2f\n', ...
        xx_abs(test_row, test_col)*cos(dir_as_motion), ...
        xx_abs(test_row, test_col)*sin(dir_as_motion));

fprintf('\n=== INTERPRETATION 2: Neurons encode ORIENTATION ===\n');
fprintf('  Orientation: %.1f°\n', rad2deg(tt(test_row, test_col)));
fprintf('  Motion direction (ori+90°): %.1f°\n', rad2deg(dir_as_orientation));
fprintf('  Velocity components: vx=%.2f, vy=%.2f\n', ...
        xx_abs(test_row, test_col)*cos(dir_as_orientation), ...
        xx_abs(test_row, test_col)*sin(dir_as_orientation));

% Visualize all neurons
figure('Position', [100 100 1200 500]);

subplot(1,2,1);
% Plot as motion directions
quiver(zeros(numel(xx),1), zeros(numel(xx),1), ...
       xx_abs(:).*cos(tt(:)), xx_abs(:).*sin(tt(:)), 0.5, 'b');
hold on;
% Highlight the peak neuron
quiver(0, 0, xx_abs(test_row,test_col)*cos(tt(test_row,test_col)), ...
       xx_abs(test_row,test_col)*sin(tt(test_row,test_col)), 0, 'r', 'LineWidth', 3);
axis equal; grid on;
title('Interpretation 1: Neurons encode MOTION DIRECTION');
xlabel('V_x'); ylabel('V_y');
legend('All neurons', 'Peak neuron');

subplot(1,2,2);
% Plot as orientations → motion at +90°
tt_as_motion = tt + pi/2;
quiver(zeros(numel(xx),1), zeros(numel(xx),1), ...
       xx_abs(:).*cos(tt_as_motion(:)), xx_abs(:).*sin(tt_as_motion(:)), 0.5, 'b');
hold on;
quiver(0, 0, xx_abs(test_row,test_col)*cos(tt_as_motion(test_row,test_col)), ...
       xx_abs(test_row,test_col)*sin(tt_as_motion(test_row,test_col)), 0, 'r', 'LineWidth', 3);
axis equal; grid on;
title('Interpretation 2: Neurons encode ORIENTATION (motion at ori+90°)');
xlabel('V_x'); ylabel('V_y');
legend('All neurons', 'Peak neuron');

% Show the heatmap with proper labels
figure('Position', [100 100 800 600]);
imagesc(param_new.pref_vel, rad2deg(theta_cell_OUT), ones(size(xx)));
colormap(gray);
hold on;
% Mark the peak
plot(param_new.pref_vel(test_col), rad2deg(theta_cell_OUT(test_row)), ...
     'r*', 'MarkerSize', 30, 'LineWidth', 3);
xlabel('Preferred Velocity');
ylabel('Orientation Channel (degrees)');
title('Neuron Grid (red * = peak activity location)');
set(gca, 'YDir', 'normal');
grid on;

fprintf('\n=== QUESTION FOR YOU ===\n');
fprintf('Looking at the velocity vector plots:\n');
fprintf('  - Which interpretation matches your expected plaid motion?\n');
fprintf('  - Your plaid should move at 30°\n');
fprintf('  - If peak neuron points at ~30°: use Interpretation 1 (no pi/2)\n');
fprintf('  - If peak neuron points at ~120° (perpendicular): use Interpretation 2 (add pi/2)\n');