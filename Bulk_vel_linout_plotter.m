axis on;        % Ensure axes are shown
box on;         % Draw a box around the plot

% Define magnetic field labels and file suffixes
field = '1';
colors = {'b', 'r'};  % blue, red, green, black
markers = {'o', 's'};
% offon = {'on', 'off'};
offon = {'on'};
hold on;



for idx = 1:length(offon)
    
    % Load metadata and simulation resolution
    onoff_suffix = offon{idx};
    xrun_file = load([field 'T_' onoff_suffix '_omega/x_run_details.txt']);
    Cx_data = load([field 'T_' onoff_suffix '_omega/Cx_data.txt']);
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
    v_0 = lambda_0 / tau_0; % m/s
   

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
    
    % Load B-field data and convert to SI units
    N = Cx_data;
    
    for i = 1:(ny*n)
        for j = 1:nx
            N(i,j) = N(i,j) * v_0;
        end
    end
    
    % Axis limits
    Xmax = max(x); Xmin = min(x);
    Ymax = max(y); Ymin = min(y);
    
    % Find min and max B-field for consistent color axis
    minimum = min(N(:));
    maximum = max(N(:));
    
    % Define radial line from center
    cx = round(nx / 2);   % center x index
    cy = round(ny / 2);   % center y index
    
    n_steps = min(nx - cx, ny - cy);  % max diagonal length without overflow
    
    ix = cx:(cx + n_steps - 1);
    iy = cy:(cy + n_steps - 1);
    
    radial_distance = sqrt((x(ix) - x(cx)).^2 + (y(iy) - y(cy)).^2) / 1e-3;
    
    % Extract B-field values along radial line for selected time step
    j = time_step;
    lineout = arrayfun(@(i) N((j-1)*ny + iy(i), ix(i)), 1:n_steps);
    
    % Plot
    plot(radial_distance, lineout, 'DisplayName', [field 'T Nernst ' offon{idx}]);
    title(['Cx Radial Lineout from Center (time= ' num2str(time_step_ns) 'ns)']);
    xlabel('Radial distance (mm)');
    ylabel('Bulk x-velocity (m/s)');
    legend('Location', 'best');
    grid on;
    axis tight;
    disp(size(lineout))
end
