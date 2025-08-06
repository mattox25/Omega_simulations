axis on;        
box on;         

field = '1';
colors = {'b', 'r'};
markers = {'o', 's'};
onoff = {'on', 'off'};

% Data containers
N_all = cell(1, 2);   % data for 'on' and 'off'
labels = cell(1, 2);  % Plot labels
x_all = cell(1, 2);   % x-coordinates
y_all = cell(1, 2);   % y-coordinates

for idx = 1:length(onoff)
    
    % Load metadata and simulation resolution
    onoff_suffix = onoff{idx};

    xrun_file = load([field 'T_' onoff_suffix '_omega/x_run_details.txt']);
    Cx_data = load([field 'T_' onoff_suffix '_omega/Cx_data.txt']);
    achieved_outputs = load([field 'T_' onoff_suffix '_omega/achieved_outputs.txt']);
    normalisations = load([field 'T_' onoff_suffix '_omega/normalisations.txt']);

    ao = achieved_outputs;
    M = xrun_file;

    nx = M(1); 
    ny = M(2); 
    n = ao(1);

    T_0 = normalisers(1) / 1.6022E-19;
    lambda_0 = normalisers(3);
    eovermtau_0 = normalisers(4);
    tau_0 = normalisers(5);  % For time conversion
    v_0 = lambda_0 / tau_0;

    % Coordinates
    x = zeros(1, nx);
    y = zeros(1, ny);
    for i = 1:nx
        x(i) = M(i+3) * lambda_0;
    end
    for i = 1:ny
        y(i) = M(i+nx+3) * lambda_0;
    end

    % Normalize field
    N = Cx_data * v_0;

    % Store data
    N_all{idx} = N;
    x_all{idx} = x;
    y_all{idx} = y;
    labels{idx} = [field 'T Nernst ' onoff{idx}];
end

% Axis limits
minimum = min([min(N_all{1}(:)), min(N_all{2}(:))]);
maximum = max([max(N_all{1}(:)), max(N_all{2}(:))]);

% Prepare GIF output
GIF_folder = 'GIFs';
filename = fullfile(GIF_folder, 'Cxfield_linout.gif');
figure;

disp(size(N));  % show rows and columns of N
disp(max(ix));  % show max column index being requested

for j = 1:n
    cla;

    for idx = 1:length(onoff)

        nx = length(x_all{idx});
        ny = length(y_all{idx});
        cx = round(nx / 2);              % center in x
        cy = round(ny / 2);              % center in y
        ix = cx:nx;                      % from center to right edge in x

        N = N_all{idx};

        % Define center to edge lineout (horizontal, y = center row)

        radial_distance = (x_all{1}(ix) - x_all{1}(cx)) / 1e-3;  % distance from center in mm
        line_length = length(ix);        % number of points in lineout

        lineout = N((j-1)*ny + cy, ix);  % horizontal slice at center row
        plot(radial_distance, lineout, [colors{idx}], ...
            'DisplayName', labels{idx}, 'LineWidth', 2);
        hold on;
    end

    % Get physical time (non-normalised) in ns
    time_step_ns = M(3 + 4*floor(nx / 2) + j) * tau_0 / 1e-9;

    title(['Cx-field x-lineout (t = ' num2str(time_step_ns, '%.2f') ' ns)']);
    xlabel('x position (mm)');
    ylabel('Bulk x-velocity (m/s)');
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
