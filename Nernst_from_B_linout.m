axis on;
box on;
figure;

field = '1';
onoff_suffix = 'on';  % Only 'on' case

% Load data
M = load([field 'T_' onoff_suffix '_omega/x_run_details.txt']);
B_data = load([field 'T_' onoff_suffix '_omega/B_data.txt']);
ao = load([field 'T_' onoff_suffix '_omega/achieved_outputs.txt']);
normalisers = load([field 'T_' onoff_suffix '_omega/normalisations.txt']);

nx = M(1); ny = M(2); n = ao(1);
T_0 = normalisers(1) / 1.6022E-19;
lambda_0 = normalisers(3);
eovermtau_0 = normalisers(4);
tau_0 = normalisers(5);  % For time conversion

% Normalize B-field
B_data = B_data / eovermtau_0;

% Preallocate
B_peak = zeros(1, n);
B_grad_max = zeros(1, n);
time_values = zeros(1, n);

% Loop through each timestep
for j = 1:n
    B_slice = B_data((j-1)*ny + 1 : j*ny, :);  % 2D slice at timestep j
    B_peak(j) = max(B_slice(:));              % Peak B-field

    % Compute gradient
    [dBy, dBx] = gradient(B_slice, lambda_0, lambda_0);  % spacing in meters
    grad_mag = sqrt(dBx.^2 + dBy.^2);                   % magnitude of gradient
    B_grad_max(j) = max(grad_mag(:));                   % max gradient

    % Time in ns
    time_values(j) = M(3 + nx + ny + j) * tau_0 / 1e-9;
end

% Plot 1: Peak B-field vs. time
figure;
plot(time_values, B_peak,'LineWidth', 2);
xlabel('Time (ns)');
ylabel('Peak B field (T)');
title('Peak B-field vs Time (1T)');
grid on;

% Plot 2: Max B-field gradient vs. time
figure;
plot(time_values, B_grad_max, 'LineWidth', 2);
xlabel('Time (ns)');
ylabel('Nernst Velocity? (m/s)');
title('Nernst Velocity vs Time (1T)');
grid on;

target_time_ns = 1;
[~, idx_closest] = min(abs(time_values - target_time_ns));
disp(['Nernst Velocity ' num2str(time_values(idx_closest)) ' ns is ' num2str(B_grad_max(idx_closest)) ' m/s']);
