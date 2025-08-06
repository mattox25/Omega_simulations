clear;

% Define magnetic field labels and file suffixes
% NOTE: fields AND Bfield MUST BE IN THE SAME CORRESPONDING ORDER
onoff = 'on';
field = {'1', '4', '8', '12'};
colors = {'b', 'r', 'g', 'k'};  % blue, red, green, black
markers = {'o', '^', '+', 'x'};
figure;
hold on;

for idx = 1:length(field)
    % Construct file name
    field_suffix = field{idx};
    xrun_file = [field_suffix 'T_' onoff '_omega/x_run_details.txt'];
    HP_file = [field_suffix 'T_' onoff '_omega/HP_data.txt'];

    % Load data
    M = load(xrun_file);
    data = load(HP_file);

    % Load normalisations
    norms = load([field_suffix 'T_' onoff '_omega/normalisations.txt']);
    T = norms(5);


    % Grid size
    nx = M(1);
    ny = M(2);
    n  = M(3) + 1;

    % Get center indices
    center_x_index = ceil(nx / 2);
    center_y_index = ceil(ny / 2);

    % Extract time and center values
    center = zeros(1, n);
    time_values = zeros(1, n);

    for t = 1:n
        if ny > 1 && nx > 1
            row_index = (t - 1) * ny + center_y_index;
            center(t) = data(row_index, center_x_index);
        elseif ny == 1
            center(t) = data(t, center_x_index);
        elseif nx == 1
            row_index = (t - 1) * ny + center_y_index;
            center(t) = data(row_index, 1);
        end
        time_values(t) = M(3 + nx + ny + t);
    end

    % Plot current case
    plot(time_values * T, center, [colors{idx} '-' markers{idx}], 'DisplayName', [field{idx} ' T Nernst ' onoff]);
end


% Finalize plot
xlabel('Time (s)');
ylabel('Hall Parameter');
title('Hall Parameter vs Time (Multiple B)');
legend('Location', 'best');
grid on;
hold off;
