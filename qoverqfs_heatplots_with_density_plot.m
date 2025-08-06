axis on;
box on;

% Define magnetic field label and simulation folder
field = '1';
onoff_suffix = 'on';
temp = '40';
densities = {'3ne18','75ne18','15ne19', '3ne19','6ne19', '15ne20','3ne20'};

for density = densities
    d=density{1};

    base_path = [temp 'eV_runs/' d '_' field 'T_' onoff_suffix '_omega/'];
    
    % Physical constants
    e = 1.6022e-19;
    m_e = 9.1094e-31;
    
    % Load data
    xrun_file = load([base_path 'x_run_details.txt']);
    qx_data = load([base_path 'qx_data.txt']);
    T_data = load([base_path 'T_data.txt']);
    ne_data = load([base_path 'n_e_data.txt']);
    achieved_outputs = load([base_path 'achieved_outputs.txt']);
    normalisations = load([base_path 'normalisations.txt']);
    
    % Parse metadata
    M = xrun_file;
    nx = M(1);
    ny = M(2);
    n  = achieved_outputs(1);
    
    % Extract normalisation constants
    T_0         = normalisations(1);
    n_0         = normalisations(2) / 1e6; % /cm^3
    lambda_0    = normalisations(3);
    tau_0       = normalisations(5);
    v_0         = lambda_0 / tau_0;
    
    % Time in ns for all outputs
    time_steps = zeros(1, n);
    for j = 1:n
        time_steps(j) = M(3 + 4*floor(nx / 2) + j) * tau_0 / 1e-9;
    end
    
    % Physical coordinates
    x = arrayfun(@(i) M(i + 3) * lambda_0, 1:nx);
    y = arrayfun(@(i) M(i + nx + 3) * lambda_0, 1:ny);
    
    % Center y index (fixed row)
    cy = round(ny / 2);
    cx = round(nx / 2);
    x_half = x(cx:end) / 1e-3;  % mm
    
    % Allocate arrays
    q = qx_data;
    T = T_data;
    ne = ne_data;
    qfs = zeros(size(q));
    qoverqfs = zeros(size(q));
    
    % Convert to physical units and calculate q/qfs
    for i = 1:(ny * n)
        for j = 1:nx
            q(i,j) = q(i,j) * (n_0 * m_e * v_0^3);
            T(i,j) = T(i,j) * 2 * T_0;
            ne(i,j) = ne(i,j) * n_0;
            qfs(i,j) = ne(i,j) * T(i,j)^(3/2) * sqrt(1 / m_e);
            qoverqfs(i,j) = q(i,j) / qfs(i,j);
        end
    end
    
    % Construct 2D map: rows = time steps, cols = x positions
    num_x = length(cx:nx);
    qmap = zeros(n, num_x);
    
    for j = 1:n
        % Extract q/qfs lineout along x from center to edge at y=0
        qmap(j, :) = qoverqfs((j-1)*ny + cy, cx:end);
    end
    
    % Plot 2D heatmap
    % figure;
    % imagesc(x_half, time_steps, qmap);
    % set(gca, 'YDir', 'normal');
    % 
    % colormap('jet');
    % colorbar;
    % xlabel('x (mm)');
    % ylabel('Time (ns)');
    % title('q/q_{fs} heat map (y=0)');
    % axis tight;
    
    % Find max value and its indices
    [max_val, linear_idx] = max(qmap(:));
    [row_idx, col_idx] = ind2sub(size(qmap), linear_idx);
    
    % Corresponding x and time values
    x_max = x_half(col_idx);         % in mm
    t_max = time_steps(row_idx);     % in ns
    
    % Display result in command window
    fprintf('Maximum q/qfs = %e at x = %.3f mm and time = %.3f ns (density = %e) \n', ...
            max_val, x_max, t_max, n_0);
    
    % --- Save to file ---
    output_data = [n_0, max_val, x_max, t_max];  % [density, max_q/qfs, x_mm, time_ns]
    output_filename = 'q_qfs_max_values.txt';
    
    % Check if file exists
    file_exists = exist(output_filename, 'file');
    
    % Open file for appending
    fid = fopen(output_filename, 'a');
    
    % If file didn't exist before, write the header
    if ~file_exists
        fprintf(fid, 'density\tmax_q/qfs\tx_mm\ttime_ns\n');
    end
    
    % Append the data
    fprintf(fid, '%e\t%e\t%.6f\t%.6f\n', output_data);
    
    % Close the file
    fclose(fid);
end

% Load the data file, skipping the header
data = readmatrix('q_qfs_max_values.txt', 'FileType', 'text', 'NumHeaderLines', 1);

% Extract columns
density = data(:, 1);
max_q_over_qfs = data(:, 2);

disp(density)
disp(max_q_over_qfs)

% Plot
figure;
semilogx(density, max_q_over_qfs, 'o-', 'LineWidth', 2, 'MarkerSize', 8);
xlabel('Density (cm^{-3})');
ylabel('Max q/q_{fs}');
title('Max q/q_{fs} vs Density');
axis tight;
grid on;
