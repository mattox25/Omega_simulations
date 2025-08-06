axis on;
box on;

% Define magnetic field label and simulation folder
field = '1';
onoff_suffix = 'on';
density = '3ne19';
base_path = [density '_' field 'T_' onoff_suffix '_omega/'];

% Optional colors
colors = {'b', 'r', 'g', 'k', 'm', 'c'};

% Physical constants
e = 1.6022e-19;
m_e = 9.1094e-31;

% Load data
xrun_file = load([base_path 'x_run_details.txt']);
qx_data = load([base_path 'qx_data.txt']);
T_data = load([base_path 'T_data.txt']);
ne_data = load([base_path 'n_e_data.txt']);
B_data = load([base_path 'B_data.txt']);
achieved_outputs = load([base_path 'achieved_outputs.txt']);
normalisations = load([base_path 'normalisations.txt']);

% Parse metadata
M = xrun_file;
nx = M(1);
ny = M(2);
n  = achieved_outputs(1);

% Extract normalisation constants
T_0         = normalisations(1);
n_0         = normalisations(2);
lambda_0    = normalisations(3);
tau_0       = normalisations(5);
v_0         = lambda_0 / tau_0;

% Time in ns
time_steps = zeros(1, n);
for j = 1:n
    time_steps(j) = M(3 + 4*floor(nx / 2) + j) * tau_0 / 1e-9;
end

% Target output times (ns)
target_times_ns = [0.4, 0.8, 1];
[~, selected_indices] = arrayfun(@(t) min(abs(time_steps - t)), target_times_ns);

% Physical coordinates
x = arrayfun(@(i) M(i + 3) * lambda_0, 1:nx);
y = arrayfun(@(i) M(i + nx + 3) * lambda_0, 1:ny);

% Center y index (fixed row)
cy = round(ny / 2);
cx = round(nx / 2);
x_half = x(cx:end) / 1e-3;  % x (in mm) from center to edge

% Allocate arrays
q = qx_data;
T = T_data;
ne = ne_data;
qfs = zeros(size(q));
qoverqfs = zeros(size(q));

% Convert to physical units
for i = 1:(ny * n)
    for j = 1:nx
        q(i,j) = q(i,j) * (n_0 * m_e * v_0^3);
        T(i,j) = T(i,j) * 2 * T_0;
        ne(i,j) = ne(i,j) * n_0;
        qfs(i,j) = ne(i,j) * T(i,j)^(3/2) * sqrt(1 / m_e);
        qoverqfs(i,j) = q(i,j) / qfs(i,j);
    end
end

% Plotting
figure;
hold on;

for k = 1:length(selected_indices)
    j = selected_indices(k);
    this_time = time_steps(j);

    % Extract q/qfs along x from center to right edge
    lineout = qoverqfs((j-1)*ny + cy, cx:end);
    B_lineout = B_data((j-1)*ny + cy, cx:end);
    % Choose color
    color = colors{mod(k-1, length(colors)) + 1};

    % Plot
    plot(x_half, lineout, color, 'DisplayName', [num2str(this_time, '%.2f') ' ns']);
end

% Labels
title('q/q_{fs} lineouts along x from center to edge (y = 0)');
xlabel('x (mm)');
ylabel('q/q_{fs}');
legend('Location', 'best');
grid on;
axis tight;
