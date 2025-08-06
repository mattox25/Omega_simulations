axis on;        % Ensure axes are shown
box on;         % Draw a box around the plot

% Define magnetic field labels and file suffixes
field = '1';
colors = {'b', 'r'};  % blue, red, green, black
markers = {'o', 's'};
offon = {'on', 'off'};
figure;
hold on;


for idx = 1:length(offon)
 
    % Construct file names
    onoff_suffix = offon{idx};
    xrun_file = [field 'T_' onoff_suffix '_omega/x_run_details.txt'];
    T_file = [field 'T_' onoff_suffix '_omega/T_data.txt'];

    % Load data
    M = load(xrun_file);
    T_data = load(T_file);

    % Load normalisations
    norms = load([field 'T_' onoff_suffix '_omega/normalisations.txt']);
    T = norms(5);
    T0 = norms(1) / 1.6022E-19; %this is in eV, (40eV)

    % Grid size
    nx = M(1);
    ny = M(2);
    n  = M(3) + 1;

    % Get center indices
    center_x_index = ceil(nx / 2);
    center_y_index = ceil(ny / 2);

    % Extract time and center temperature values
    center_temp = zeros(1, n);
    time_values = zeros(1, n);

    for t = 1:n
        if ny > 1 && nx > 1
            row_index = (t - 1) * ny + center_y_index;
            center_temp(t) = T_data(row_index, center_x_index);
        elseif ny == 1
            center_temp(t) = T_data(t, center_x_index);
        elseif nx == 1
            row_index = (t - 1) * ny + center_y_index;
            center_temp(t) = T_data(row_index, 1);
        end
        time_values(t) = M(3 + nx + ny + t) / 1e-9;
    end

    % Plot current case
    plot(time_values * T, center_temp * 2 * T0, [colors{idx} '-' markers{idx}], 'DisplayName', ['nernst ' onoff_suffix ' (' field 'T)']);
    matlab2tikz(['Temp' field 'T.tex'], 'showAxisLabels', true);
end

% Finalize plot
xlabel('Time (ns)');
ylabel('Center Point Temperature (eV)');
title(['Temperature at Center vs. Time (', field 'T)']);
legend('Location', 'best');
grid on;
hold off;
