axis on;        % Ensure axes are shown
box on;         % Draw a box around the plot

% Define magnetic field labels and file suffixes
field = '1';
colors = {'b', 'r'};  % blue, red, green, black
markers = {'o', 's'};
figure;
hold on;


% Construct file names
xrun_file = [field 'T_on_omega/x_run_details.txt'];
NL_file = [field 'T_on_omega/non_locality.txt'];
qx_ne18 = load(['ne18_' field 'T_on_omega/qx_data.txt']);
qy_ne18 = load(['ne18_' field 'T_on_omega/qy_data.txt']);
qx_ne19 = load([field 'T_on_omega/qx_data.txt']);
qy_ne19 = load([field 'T_on_omega/qy_data.txt']);
% qx_ne20 = load(['ne20_' field 'T_on_omega/qx_data.txt']);
% qy_ne20 = load(['ne20_' field 'T_on_omega/qy_data.txt']);

Te_ne18 = load(['ne18_' field 'T_on_omega/T_data.txt']);
Te_ne19 = load([field 'T_on_omega/T_data.txt']);
% Te_ne20 = load(['ne20_' field 'T_on_omega/T_data.txt']);


% Load data
M = load(xrun_file);
NL_data = load(NL_file);

% Load normalisations
normalisers = load([field 'T_on_omega/normalisations.txt']);
T_0         = normalisers(1) / 1.6022E-19; % in eV
n_0         = normalisers(2);
lambda_0    = normalisers(3);
eovermtau_0 = normalisers(4);
tau_0       = normalisers(5);
m_e = 9.1093897e-31;
e = 1.60217733e-19;
v_0 = lambda_0 / tau_0;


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
time_step = 21; % Between 1 and n, for n=50, 21 corresponds to 0.4ns


qne18 = zeros(size(qx_ne18));
qne19 = zeros(size(qx_ne19));
% qne20 = zeros(size(qx_ne20));

disp(size(qx_ne18))
disp(size(Te_ne18))
disp(qx_ne18(floor(nx/2)+1))

for i = 1:(ny)
    for j = 1:nx
        qne18(i,j) = sqrt(qx_ne18(i,j) * qx_ne18(i,j) + qy_ne18(i,j) * qy_ne18(i,j)) * (n_0 * m_e * v_0 * v_0 * v_0);
        qne19(i,j) = sqrt(qx_ne19(i,j) * qx_ne19(i,j) + qy_ne19(i,j) * qy_ne19(i,j)) * (n_0 * m_e * v_0 * v_0 * v_0);
        % qne20(i,j) = sqrt(qx_ne20(i,j) * qx_ne20(i,j) + qy_ne20(i,j) * qy_ne20(i,j)) * (n_0 * m_e * v_0 * v_0 * v_0);
    end
end


q_vals = {qne18(floor(nx/2)+1, floor(ny/2)+1, time_step), qne19(floor(nx/2)+1, floor(ny/2)+1, time_step)};
T_vals = {Te_ne18(floor(nx/2)+1, floor(ny/2)+1, time_step), Te_ne19(floor(nx/2)+1, floor(ny/2)+1, time_step)};
ne = {1e18, 1e19};
qfs_vals = ne .* T_vals .^ (3/2) .* (2 / m_e) ^ (1/2);

% Plot current case
plot(ne, q_vals ./ qfs_vals);

% Finalize plot
xlabel('Time (ns)');
ylabel('q/qfs');
title(['Non-locality vs Time at Center (', field 'T)']);
xscale log
grid on;
hold off;
