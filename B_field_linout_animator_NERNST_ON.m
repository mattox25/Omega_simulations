axis on;        
box on;         

field = '1';
color = 'b';     
marker = 'o';
onoff_suffix = 'on';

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

% Axis limits
minimum = min(N(:));
maximum = max(N(:));

% Define center to edge lineout (horizontal, y = center row)
cx = round(nx / 2);              % center in x
cy = round(ny / 2);              % center in y
ix = cx:nx;                      % from center to right edge in x
radial_distance = (x(ix) - x(cx)) / 1e-3;  % distance from center in mm

% Prepare GIF output
GIF_folder = 'GIFs';
filename = fullfile(GIF_folder, 'Bfield_lineout_on.gif');
figure;

for j = 1:n
    cla;

    B_line = N((j-1)*ny + cy, ix);  % horizontal slice at center row
    plot(radial_distance, B_line, [color '-' marker], ...
        'DisplayName', [field 'T Nernst on'], 'LineWidth', 2);
    hold on;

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
