B_data = load('1T_on_omega/B_data.txt');
T_data = load('1T_on_omega/T_data.txt');
xrun_file = load('1T_on_omega/x_run_details.txt');
achieved_outputs = load('1T_on_omega/achieved_outputs.txt');
normalisations = load( '1T_on_omega/normalisations.txt');

ao = achieved_outputs;
M = xrun_file;
normalisers = normalisations;

nx = M(1);       % number of x grid points
ny = M(2);       % number of y grid points
n  = ao(1);      % number of time outputs

T_0         = normalisers(1) / 1.6022E-19; % in eV
n_0         = normalisers(2);
lambda_0    = normalisers(3);
eovermtau_0 = normalisers(4);
tau_0       = normalisers(5);
   

time_step = 9;
time_step_ns = M(3 + 4*floor(nx / 2) + time_step) * tau_0 / 1e-9;
disp(['Sim time in ns:' num2str(time_step_ns) 'ns'])

rows = (time_step-1)*ny + 1 : time_step*ny;
B_slice = B_data(rows, :) / eovermtau_0;  % This gives a [ny x nx] matrix, in Tesla
T_slice = T_data(rows, :) * 2 * T_0;  % This gives a [ny x nx] matrix, in eV

save('B_data_400ps.txt', 'B_slice', '-ascii');