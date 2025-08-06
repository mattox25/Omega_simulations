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

%==========================================================================
%==========================================================================


axis on;        % Ensure axes are shown
box on;         % Draw a box around the plot

% Define magnetic field labels and file suffixes
field = '1';
figure;
hold on;

% Load metadata and simulation resolution. NERNST ON
xrun_file = load([field 'T_on_omega/x_run_details.txt']);
T_data = load([field 'T_on_omega/T_data.txt']);
B_data = load([field 'T_on_omega/B_data.txt']);
qx_data = load([field 'T_on_omega/qx_data.txt']);
HP_data = load([field 'T_on_omega/HP_data.txt']);
ne_data = load([field 'T_on_omega/n_e_data.txt']);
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
disp(v_0)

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

nernst_velx = zeros(size(T));

%convert to microns========================================================

for i = 1:(ny*n)
    for j = 1:nx
        T(i,j) = T(i,j) * 2 * T_0; 
        B(i,j) = B(i,j) / eovermtau_0;
        ne(i,j) = ne(i, j) * n_0;
        % qx(i,j) = qx(i,j) / (n_0 * m_e * v_0 * v_0 * v_0);
        beta_w = beta_wedge(chi(i,j));
        kappa_p = kappa_perp(chi(i,j));
        nernst_velx(i,j) = (beta_w * qx(i,j)) / (kappa_p * chi(i,j) * ne(i,j) * T(i,j)); %Bissel
        % nernst_velx(i,j) = (beta_w * qx(i,j)) / (kappa_p * chi(i,j) * ne(i,j) * T(i,j));
        % nernst_velx(i,j) = (2 / 5) * qx(i,j) / (e * ne(i,j) * T(i,j)); % Ridgers approx
    end
end

% Axis limits
    Xmax = max(x); Xmin = min(x);
    Ymax = max(y); Ymin = min(y);
    
    % Define radial line from center
    cx = round(nx / 2);   % center x index
    cy = round(ny / 2);   % center y index
    
    n_steps = min(nx - cx, ny - cy);  % max diagonal length without overflow
    
    ix = cx:(cx + n_steps - 1);
    iy = cy:(cy + n_steps - 1);
    
    radial_distance = sqrt((x(ix) - x(cx)).^2 + (y(iy) - y(cy)).^2) / 1e-3;
    
    % Extract  values along radial line for selected time step
    j = time_step;
    lineout = arrayfun(@(i) nernst_velx((j-1)*ny + iy(i), ix(i)), 1:n_steps);
    
    % Plot
    plot(radial_distance, lineout, 'DisplayName', [field 'T']);
    title(['Nernst Velocity x-component Radial Lineout from Center (time= ' num2str(time_step_ns) 'ns)']);
    xlabel('Radial distance (mm)');
    ylabel('Nernst Velocity (m/s)');
    legend('Location', 'best');
    grid on;
    axis tight;