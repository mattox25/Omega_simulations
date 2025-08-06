axis on;        
box on;         

field = '1';
colors = {'b', 'r'};     % 'on' -> blue, 'off' -> red
markers = {'o', 's'};
offon = {'on, off'};

% Data containers
N_all = cell(1, 2);   % B-field data for 'on' and 'off'
labels = cell(1, 2);  % Plot labels
x_all = cell(1, 2);   % x-coordinates
y_all = cell(1, 2);   % y-coordinates

for idx = 1
    onoff_suffix = offon{idx};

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

    % Coordinates
    x = zeros(1, nx);
    y = zeros(1, ny);
    for i = 1:nx
        x(i) = M(i+3) * lambda_0;
    end
    for i = 1:ny
        y(i) = M(i+nx+3) * lambda_0;
    end

    % Normalize B-field
    N = B_data / eovermtau_0;

    % Store data
    N_all{idx} = N;
    x_all{idx} = x;
    y_all{idx} = y;
    labels{idx} = [field 'T Nernst ' offon{idx}];
end

% Axis limits
minimum = min([min(N_all{1}(:)), min(N_all{2}(:))]);
maximum = max([max(N_all{1}(:)), max(N_all{2}(:))]);

% Define center to edge lineout (horizontal, y = center row)
nx = length(x_all{1});
ny = length(y_all{1});
cx = round(nx / 2);              % center in x
cy = round(ny / 2);              % center in y
ix = cx:nx;                      % from center to right edge in x
radial_distance = (x_all{1}(ix) - x_all{1}(cx)) / 1e-3;  % distance from center in mm
line_length = length(ix);        % number of points in lineout

% Prepare GIF output
GIF_folder = 'GIFs';
filename = fullfile(GIF_folder, 'Bfield_linout.gif');
figure;

for j = 1:n
    cla;

    for idx = 1:2
        N = N_all{idx};
        B_line = N((j-1)*ny + cy, ix);  % horizontal slice at center row
        plot(radial_distance, B_line, [colors{idx} '-' markers{idx}], ...
            'DisplayName', labels{idx}, 'LineWidth', 2);
        hold on;
    end

    % Get physical time (non-normalised) in ns
    time_step_ns = M(3 + 4*floor(nx / 2) + j) * tau_0 / 1e-9;

    title(['B-field x-lineout (t = ' num2str(time_step_ns, '%.2f') ' ns)']);
    xlabel('x position (mm)');
    ylabel('B field (T)');
    legend('Location', 'northwest');
    grid on;
    xlim([min(radial_distance), max(radial_distance)]);
    ylim([minimum, maximum]);
    drawnow;

    % Save frame to GIF
    frame = getframe(gcf);
    im = frame2im(frame);
    [imind, cm] = rgb2ind(im, 256);
    if j == 1
        imwrite(imind, cm, filename, 'gif', 'Loopcount', inf, 'DelayTime', 0.3);
    else
        imwrite(imind, cm, filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.3);
    end
end
