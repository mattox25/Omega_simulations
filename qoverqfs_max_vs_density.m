% Load the data file, skipping the header
data = readmatrix('q_qfs_max_values.txt', 'FileType', 'text', 'NumHeaderLines', 1);

% Extract columns
density = data(:, 1);
max_q_over_qfs = data(:, 2);

disp(density)
disp(max_q_over_qfs)

% Plot
figure;
semilogx(density, max_q_over_qfs, 'o-', 'LineWidth', 2, 'MarkerSize', 8);
xlabel('Density (cm^{-3})');
ylabel('Max q/q_{fs}');
title('Max q/q_{fs} vs Density');
grid on;
