axis on;        
box on;         

field = '1';
colors = {'b', 'r'};     % 'on' -> blue, 'off' -> red
markers = {'o', 's'};
onoff = {'on'};
density = '3ne19';
base_path = [density '_' field 'T_' onoff_suffix '_omega/'];

% Data containers
N_all = cell(1, 2);   % T-field data for 'on' and 'off'
labels = cell(1, 2);  % Plot labels
x_all = cell(1, 2);   % x-coordinates
y_all = cell(1, 2);   % y-coordinates

for idx = 1:length(onoff)
    onoff_suffix = onoff{idx};

    % Load data
    xrun_file = load([base_path 'x_run_details.txt']);
    qx_data = load([base_path 'qx_data.txt']);
    T_data = load([base_path 'T_data.txt']);
    ne_data = load([base_path 'n_e_data.txt']);
    B_data = load([base_path 'B_data.txt']);
    achieved_outputs = load([base_path 'achieved_outputs.txt']);
    normalisations = load([base_path 'normalisations.txt']);


    nx = M(1); 
    ny = M(2); 
    n = ao(1);
    
    T_0 = normalisers(1) / 1.6022E-19;
    lambda_0 = normalisers(3);
    eovermtau_0 = normalisers(4);
    tau_0 = normalisers(5);

    % Coordinates
    x = zeros(1, nx);
    y = zeros(1, ny);
    for i = 1:nx
        x(i) = M(i+3) * lambda_0;
    end
    for i = 1:ny
        y(i) = M(i+nx+3) * lambda_0;
    end

    % Normalize T-field
    N = T_data * 2 * T_0;

    % Store data
    N_all{idx} = N;
    x_all{idx} = x;
    y_all{idx} = y;
    labels{idx} = [field 'T Nernst ' onoff{idx}];
end

% Common axis setup
minimum = min([min(N_all{1}(:)), min(N_all{2}(:))]);
maximum = max([max(N_all{1}(:)), max(N_all{2}(:))]);

% Define horizontal lineout across entire x-domain at center y
nx = length(x_all{1});
ny = length(y_all{1});
cy = round(ny / 2);         % index of vertical center
ix = 1:nx;                  % use full x range
lineout_x = x_all{1}(ix) / 1e-3;   % x-coordinates for lineout, convert to mm

% Prepare output folder and file
output_folder = 'GIFs';
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end
gif_filename = fullfile(output_folder, 'temp_linout.gif');

% Animate and save to GIF
figure;

for j = 1:n
    cla;  % Clear plot

    for idx = 1:length(onoff)
        N = N_all{idx};
        % Extract full lineout at row cy for timestep j
        T_line = N((j-1)*ny + cy, ix);
        plot(lineout_x, T_line, [colors{idx} '-'], ...
            'DisplayName', labels{idx}, 'LineWidth', 2);
        hold on;
    end

    time_step_ns = M(3 + 4*floor(nx / 2) + j) * tau_0 / 1e-9;
    title(['Temperature Lineout (timestep = ' num2str(time_step_ns, '%.2f') ' ns)']);
    xlabel('x position (mm)');
    ylabel('Temperature (eV)');
    legend('Location', 'best');
    grid on;
    xlim([min(lineout_x), max(lineout_x)]);
    ylim([minimum, maximum]);
    drawnow;

    % Save current frame to GIF
    frame = getframe(gcf);
    im = frame2im(frame);
    [imind, cm] = rgb2ind(im, 256);
    if j == 1
        imwrite(imind, cm, gif_filename, 'gif', 'Loopcount', inf, 'DelayTime', 0.2);
    else
        imwrite(imind, cm, gif_filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.2);
    end
end

fprintf('The maximum temperature is %.2f', max(T_line))
