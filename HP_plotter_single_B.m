axis on;        % Ensure axes are shown
box on;         % Draw a box around the plot

% Define magnetic field labels and file suffixes
field = '4';
colors = {'b', 'r'};  % blue, red, green, black
markers = {'o', 's'};
offon = {'on', 'off'};
figure;
hold on;

for idx = 1:length(offon)
    % Construct file names
    onoff_suffix = offon{idx};
    xrun_file = [field 'T_' onoff_suffix '_omega/x_run_details.txt'];
    HP_file = [field 'T_' onoff_suffix '_omega/HP_data.txt'];

    % Load data
    M = load(xrun_file);
    HP_data = load(HP_file);

    % Load normalisations
    norms = load([field 'T_' onoff_suffix '_omega/normalisations.txt']);
    T = norms(5);
    T0 = norms(1) / 1.6022E-19; % convert to eV

    % Grid size
    nx = M(1);
    ny = M(2);
    n  = M(3) + 1;

    % Get center indices
    center_x_index = ceil(nx / 2);
    center_y_index = ceil(ny / 2);

    % Extract time and center temperature values
    center = zeros(1, n);
    time_values = zeros(1, n);

    for t = 1:n
        if ny > 1 && nx > 1
            row_index = (t - 1) * ny + center_y_index;
            center(t) = HP_data(row_index, center_x_index);
        elseif ny == 1
            center(t) = HP_data(t, center_x_index);
        elseif nx == 1
            row_index = (t - 1) * ny + center_y_index;
            center(t) = HP_data(row_index, 1);
        end
        time_values(t) = M(3 + nx + ny + t) / 1e-9;
    end

    % Plot current case
    plot(time_values * T, center, [colors{idx} '-' markers{idx}], 'DisplayName', ['nernst ' onoff_suffix ' (' field 'T)']);
    matlab2tikz(['HP' field 'T.tex'], 'showAxisLabels', true);
end

% Finalize plot
xlabel('Time (ns)');
ylabel('Hall Parameter');
title(['Hall Parameter vs Time (', field 'T)']);
legend('Location', 'best');
grid on;
hold off;
