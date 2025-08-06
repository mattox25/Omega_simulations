%==========================================================================
%==========================================================================
function result = beta_wedge(chi)
% Calculates the wedge beta transport coefficient for Neon (Z=10), m=2.
% Coefficients are based on Epperlein and Haines (1985).

    beta_0 = 2.70;
    beta_1 = 1.5;

    b_0 = 0.486;
    b_1 = 3.09;
    b_2 = 7.41;

    numerator = chi * (beta_1 * chi + beta_0);
    denominator = chi^3 + b_2 * chi^2 + b_1 * chi + b_0;

    result = numerator / denominator;
end

function result = beta_perp(chi)
    % Calculates the perpendicular beta transport coefficient for Neon (Z=10), m=2.
    % Coefficients from Epperlein and Haines (1985)

    beta_0 = 1920.0;
    beta_1 = 6.33;

    b_0 = 3740.0;
    b_1 = 12900.0;
    b_2 = 772.0;

    numerator = beta_1 * chi + beta_0;
    denominator = (chi^3 + b_2 * chi^2 + b_1 * chi + b_0)^(8.0 / 9.0);

    result = numerator / denominator;
end

function result = kappa_perp(chi)
% Calculates the perpendicular kappa transport coefficient for Neon (Z=10), m=2.
% Coefficients are based on Epperlein and Haines (1985).

    kappa_0 = 7.44;
    kappa_1 = 3.39;

    c_0 = 0.77;
    c_1 = 4.63;
    c_2 = 8.71;

    numerator = kappa_1 * chi + kappa_0;
    denominator = chi^3 + c_2 * chi^2 + c_1 * chi + c_0;

    result = numerator / denominator;
end


function result = psi_perp(chi)
    % Calculates the perpendicular beta transport coefficient for Neon (Z=10), m=2.
    % Coefficients from Epperlein and Haines (1985)

    beta_0 = 1920.0;
    beta_1 = 6.33;

    b_0 = 3740.0;
    b_1 = 12900.0;
    b_2 = 772.0;

    numerator = beta_1 * chi + beta_0;
    denominator = (chi^3 + b_2 * chi^2 + b_1 * chi + b_0)^(8.0 / 9.0);

    result = numerator / denominator + 5 / 2;
end
%==========================================================================
%==========================================================================


axis on;        % Ensure axes are shown
box on;         % Draw a box around the plot
figure;
% Define magnetic field labels and file suffixes
field = '1';
hold on;

% Load metadata and simulation resolution. NERNST ON
xrun_file = load([field 'T_on_omega/x_run_details.txt']);
T_data = load([field 'T_on_omega/T_data.txt']);
B_data = load([field 'T_on_omega/B_data.txt']);
qx_data = load([field 'T_on_omega/qx_data.txt']);
qy_data = load([field 'T_on_omega/qy_data.txt']);
HP_data = load([field 'T_on_omega/HP_data.txt']);
ne_data = load([field 'T_on_omega/n_e_data.txt']);
jx_data = load([field 'T_on_omega/jx_data.txt']);
jy_data = load([field 'T_on_omega/jy_data.txt']);
Cx_data = load([field 'T_on_omega/Cx_data.txt']);
Cy_data = load([field 'T_on_omega/Cy_data.txt']);
achieved_outputs = load([field 'T_on_omega/achieved_outputs.txt']);
normalisations = load([field 'T_on_omega/normalisations.txt']);


ao = achieved_outputs;
M = xrun_file;
nx = M(1);       % number of x grid points
ny = M(2);       % number of y grid points
n  = ao(1);      % number of time outputs

% Load normalisation factors
normalisers = normalisations;

T_0         = normalisers(1) ; % in J (divide by 1.6022E-19 to get eV)
n_0         = normalisers(2);
lambda_0    = normalisers(3);
eovermtau_0 = normalisers(4);
tau_0       = normalisers(5);
m_e = 9.1093897e-31;
e = 1.60217733e-19;
v_0 = lambda_0 / tau_0;

% Choose the timestep to plot (between 1 and n)
time_step = n;  % <-- change this as needed

% Check if chosen timestep is valid
if time_step < 1 || time_step > n
    error('time_step must be between 1 and %d', n);
end

% Convert the time step integer to the real simulation time 
time_step_ns = M(3 + 4*floor(nx / 2) + time_step) * tau_0 / 1e-9; % This is the non-normalised time step in nanoseconds


% Generate spatial coordinates
for i = 1:nx
    x(i) = (M(i+3) * lambda_0);
end

for i = 1:ny
    y(i) = (M(i+nx+3) * lambda_0); 
end

% Load data and remove normalisations
T = T_data;
B = B_data;
chi = HP_data;
ne = ne_data; 
qx = qx_data;
qy = qy_data;
Cx = Cx_data;
Cy = Cy_data;
jx = jx_data;
jy = jy_data;

nernst_velx = zeros(size(B));
nernst_vel = zeros(size(B));
q = zeros(size(qx));
q_psi = zeros(size(qx));
q_psix = zeros(size(qx));
q_psiy = zeros(size(qy));

for i = 1:(ny*n)
    for j = 1:nx
        T(i,j) = T(i,j) * 2 * T_0; 
        B(i,j) = B(i,j) / eovermtau_0;
        ne(i,j) = ne(i, j) * n_0;
        q(i,j) = sqrt(qx(i,j) * qx(i,j) + qy(i,j) * qy(i,j)) * (n_0 * m_e * v_0 * v_0 * v_0);
        beta_w = beta_wedge(chi(i,j));
        kappa_p = kappa_perp(chi(i,j));
        nernst_vel(i,j) = (beta_w * q(i,j)) / (kappa_p * chi(i,j) * ne(i,j) * T(i,j)); %Bissel

        q_psix(i,j) = 5/2 * n_e(i,j) * T_e * (1 + 2 / 5 * psi_perp(chi(i,j))) * Cx + beta_wedge(chi(i,j) * jx(i,j) * B(i,j) * T(i,j) / e);
        q_psiy(i,j) = 5/2 * n_e(i,j) * T_e * (1 + 2 / 5 * psi_perp(chi(i,j))) * Cx - beta_wedge(chi(i,j) * jy(i,j) * B(i,j) * T(i,j) / e);
        q_psi(i,j) = sqrt(q_psix(i,j) * q_psix(i,j) + q_psiy(i,j) * q_psiy(i,j));
        
        % nernst_velx(i,j) = (beta_w * qx(i,j)) / (kappa_p * chi(i,j) * ne(i,j) * T(i,j));
        % nernst_velx(i,j) = (2 / 5) * qx(i,j) / (e * ne(i,j) * T(i,j)); % Ridgers approx
    end
end

% Axis limits
Xmax = max(x); Xmin = min(x);
Ymax = max(y); Ymin = min(y);

time_values = zeros(n, 1);
nernst_peaks = zeros(n, 1);

for t = 1:n
    time_values(t) = M(3 + nx + ny + t) * tau_0 / 1e-9;
    lineout = nernst_vel((t-1)*ny + 1 : t*ny, :);  % 2D slice at timestep j
    nernst_peaks(t) = max(lineout(:));
end

% Plot
plot(time_values, nernst_peaks);          
legend([field 'T']);                  
title(['Nernst Velocity  vs Time']);
xlabel('Time (ns)');
ylabel('Nernst Velocity (m/s)');
legend('Location', 'best');
grid on;

% Define desired time in ns
desired_time_ns = 0.4;
second_desired_time_ns = 1;

% Find index of time closest to 0.4 ns
[~, idx_closest] = min(abs(time_values - desired_time_ns));
[~, idx_closest_second] = min(abs(time_values - second_desired_time_ns));

% Get corresponding Nernst velocity
nernst_at_0_4ns = nernst_peaks(idx_closest);
nernst_at_1ns = nernst_peaks(idx_closest_second);

% Print resultidx_closest_second
fprintf('Peak Nernst velocity at %.2f ns is %.3e m/s\n', ...
        time_values(idx_closest), nernst_at_0_4ns);

fprintf('Peak Nernst velocity at %.2f ns is %.3e m/s\n', ...
        time_values(idx_closest_second), nernst_at_1ns);