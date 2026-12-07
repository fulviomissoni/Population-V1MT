% Animazione DVS Camera vs Camera Normale
clear; close all; clc;

% Parametri temporali
duration = 2; % secondi
fps = 25; % frame al secondo
n_frames = duration * fps; % 50 frames totali
rotations_per_sec = 0.0001; % giri al secondo

% Parametri della scena
outer_radius = 1;
inner_radius = 0.15;
orbit_radius = 0.6; % Raggio dell'orbita del cerchio interno

% Risoluzione dell'immagine
img_size = 64;
[X, Y] = meshgrid(linspace(-1.2, 1.2, img_size));

% Pre-allocazione per gli stack delle camere
normal_camera_stack = zeros(img_size, img_size, n_frames);
dvs_events = [];
prev_intensity = [];

% Nome file
gif_filename = 'dvs_animation.gif';

% Setup della figura con layout personalizzato
fig = figure('Position', [50, 50, 1600, 800], 'Color', 'w');

for frame = 1:n_frames
    clf(fig);
    
    % Tempo corrente e angolo di rotazione
    t = (frame - 1) / fps;
    angle = 2*pi * rotations_per_sec * t;
    
    % Posizione del cerchio interno sull'orbita
    center_x = orbit_radius * cos(angle);
    center_y = orbit_radius * sin(angle);
    
    % === Crea immagine della scena corrente ===
    R = sqrt(X.^2 + Y.^2);
    intensity = ones(img_size) * 0.9; % Sfondo chiaro
    intensity(R <= outer_radius) = 0.7; % Cerchio esterno grigio
    
    % Cerchio interno
    R_inner = sqrt((X - center_x).^2 + (Y - center_y).^2);
    intensity(R_inner <= inner_radius) = 0.2; % Cerchio interno scuro
    
    % Salva frame corrente
    normal_camera_stack(:, :, frame) = intensity;
    
    % === PANEL SINISTRA: Scena vista dalla camera (2x2) ===
    subplot(2, 2, [1, 3]); % Occupa tutta la colonna sinistra
    
    % Disegna cerchio esterno
    theta = linspace(0, 2*pi, 100);
    x_outer = outer_radius * cos(theta);
    y_outer = outer_radius * sin(theta);
    fill(x_outer, y_outer, [0.9 0.9 0.9], 'EdgeColor', 'k', 'LineWidth', 2);
    hold on;
    
    % Disegna l'orbita (tratteggiata)
    x_orbit = orbit_radius * cos(theta);
    y_orbit = orbit_radius * sin(theta);
    plot(x_orbit, y_orbit, 'k--', 'LineWidth', 1);
    
    % Disegna cerchio interno nella posizione corrente
    x_inner = center_x + inner_radius * cos(theta);
    y_inner = center_y + inner_radius * sin(theta);
    fill(x_inner, y_inner, [0.2 0.4 0.8], 'EdgeColor', 'k', 'LineWidth', 2);
    
    axis equal;
    axis([-1.3 1.3 -1.3 1.3]);
    title('Vista dalla Camera', 'FontSize', 16, 'FontWeight', 'bold');
    grid on;
    set(gca, 'FontSize', 12);
    
    % === Genera eventi DVS ===
    if frame > 1
        intensity_change = abs(intensity - prev_intensity);
        threshold = 0.05;
        [event_row, event_col] = find(intensity_change > threshold);
        
        if ~isempty(event_row)
            % Converti indici in coordinate spaziali
            for i = 1:length(event_row)
                x_coord = X(event_row(i), event_col(i));
                y_coord = Y(event_row(i), event_col(i));
                dvs_events = [dvs_events; x_coord, y_coord, frame];
            end
        end
    end
    
    % === PANEL DESTRA ALTO: Camera Normale - Stack 3D ===
    subplot(2, 2, 2);
    
    % Mostra tutti i frame fino ad ora in 3D (tempo su asse X)
    for f = 1:10:frame
        t_pos = f; % Posizione temporale
        surf(ones(size(X)) * t_pos, X, Y, normal_camera_stack(:, :, f), ...
             'EdgeColor', 'none', 'FaceAlpha', 0.7);
        hold on;
    end
    
    colormap(gca, gray);
    xlabel('Tempo (frame)', 'FontSize', 11);
    ylabel('X', 'FontSize', 11);
    zlabel('Y', 'FontSize', 11);
    title('Camera Normale (stack temporale)', 'FontSize', 13, 'FontWeight', 'bold');
    view(20, 30);
    xlim([0 n_frames+1]);
    ylim([-1.2 1.2]);
    zlim([-1.2 1.2]);
    grid on;
    set(gca, 'FontSize', 10);
    
    % === PANEL DESTRA BASSO: DVS Events - Traiettoria spazio-temporale ===
    subplot(2, 2, 4);
    
    if ~isempty(dvs_events)
        % Plot 3D: Tempo (X), posizione spaziale (Y, Z)
        scatter3(dvs_events(:, 3), dvs_events(:, 1), dvs_events(:, 2), ...
                 10, 'filled', 'MarkerFaceAlpha', 0.45);
        hold on;
        
        % Traccia la traiettoria media per visualizzare il movimento
        if size(dvs_events, 1) > 50
            % Raggruppa per frame e calcola centroide
            unique_frames = unique(dvs_events(:, 3));
            centroids = zeros(length(unique_frames), 3);
            
            for i = 1:length(unique_frames)
                f = unique_frames(i);
                events_at_f = dvs_events(dvs_events(:, 3) == f, :);
                centroids(i, :) = [f, mean(events_at_f(:, 1)), mean(events_at_f(:, 2))];
            end
            
            % Disegna la traiettoria
            plot3(centroids(:, 1), centroids(:, 2), centroids(:, 3), ...
                  'b-', 'LineWidth', 3, 'Color', [0.2 0.4 0.8]);
        end
    end
    
    xlabel('Tempo (frame)', 'FontSize', 11);
    ylabel('X', 'FontSize', 11);
    zlabel('Y', 'FontSize', 11);
    title(sprintf('DVS Events (%d eventi)', size(dvs_events, 1)), 'FontSize', 13, 'FontWeight', 'bold');
    grid on;
    view(20, 30);
    xlim([0 n_frames+1]);
    ylim([-1.2 1.2]);
    zlim([-1.2 1.2]);
    set(gca, 'FontSize', 10);
    colormap(gca, jet);
    
    prev_intensity = intensity;
    
    % Salva frame per GIF
    drawnow;
    frame_img = getframe(fig);
    im = frame2im(frame_img);
    [imind, cm] = rgb2ind(im, 256);
    
    if frame == 1
        imwrite(imind, cm, gif_filename, 'gif', 'Loopcount', inf, 'DelayTime', 1/fps);
    else
        imwrite(imind, cm, gif_filename, 'gif', 'WriteMode', 'append', 'DelayTime', 1/fps);
    end
    
    if mod(frame, 10) == 0
        fprintf('Frame %d/%d completato (%.1f%%)\n', frame, n_frames, 100*frame/n_frames);
    end
end

fprintf('\nAnimazione salvata come: %s\n', gif_filename);
fprintf('Durata: %.1f secondi @ %d fps\n', duration, fps);
fprintf('Rotazioni totali: %.1f\n', rotations_per_sec * duration);
fprintf('Numero totale di eventi DVS: %d\n', size(dvs_events, 1));
disp('Animazione completata!');