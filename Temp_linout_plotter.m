axis on;        % Ensure axes are shown
box on;         % Draw a box around the plot

% Define magnetic field labels and file suffixes
field = '1';
colors = {'b', 'r'};  % blue, red, green, black
markers = {'o', 's'};
onoff = {'on', 'off'};
figure;
hold on;



for idx = 1:length(onoff)
    
    % Load metadata and simulation resolution
    onoff_suffix = onoff{idx};
    xrun_file = load([field 'T_' onoff_suffix '_omega/x_run_details.txt']);
    T_data = load([field 'T_' onoff_suffix '_omega/T_data.txt']);
    achieved_outputs = load([field 'T_' onoff_suffix '_omega/achieved_outputs.txt']);
    normalisations = load([field 'T_' onoff_suffix '_omega/normalisations.txt']);

    ao = achieved_outputs;
    M = xrun_file;
    nx = M(1);       % number of x grid points
    ny = M(2);       % number of y grid points
    n  = ao(1);      % number of time outputs
    

    % Load normalisation factors
    normalisers = normalisations;
    
    T_0         = normalisers(1) / 1.6022E-19; % in eV
    n_0         = normalisers(2);
    lambda_0    = normalisers(3);
    eovermtau_0 = normalisers(4);
    tau_0       = normalisers(5);
   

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
    
    % Load data and convert to SI units
    N = T_data;
    
    for i = 1:(ny*n)
        for j = 1:nx
            N(i,j) = N(i,j) * 2 * T_0; % Convert to eV!!
        end
    end
    
    % Axis limits
    Xmax = max(x); Xmin = min(x);
    Ymax = max(y); Ymin = min(y);
    
    % Find min and max B-field for consistent color axis
    minimum = min(N(:));
    maximum = max(N(:));
    
    cy = round(ny / 2);  % Take a lineout at the vertical center (constant y)

    % X spans the entire domain
    ix = 1:nx;
    
    % Radial distance becomes just x, since y is fixed
    lineout_distance = x(ix) / 1e-3;
    
    % Extract B-field lineout along that horizontal line
    j = time_step;
    T_line = N((j-1)*ny + cy, ix);
    
    % Plot
    plot(lineout_distance, T_line, [colors{idx}], 'DisplayName', [field 'T Nernst ' onoff{idx}]);
    title(['Temperature Linout Across Center (time= ' num2str(time_step_ns) 'ns)']);
    xlabel('Distance (mm)');
    ylabel('Temperature (eV)');
    legend('Location', 'best');
    grid on;
    axis tight;
end
