% Example script for plotting max[q/qfs] against density

densities = [1e18,1e19,1e20]; % list of simulations
ntimesteps = 10; % number of timesteps per simulation
nr = 200; % resolution in 1D of each simulation

folderformat = 'folder_%g'; % Change this to whatever your folder format is (%g is the density, e.g. "1e+18")
fileformat = 'file_%s_%i.txt';  % Change this to whatever your file format is (%s is the variable, %i is the timestep)

% Create empty arrays
maxq_qfs = zeros(size(densities));
its = zeros(size(densities));
irs = zeros(size(densities));

% Loop over simulations
for i=1:length(densities)
    folder = sprintf(folderformat,densities(i));
    [maxq_qfs_tmp,it,ir] = find_maxq_qfs(folder,nr,ntimesteps);
    maxq_qfs(i) = maxq_qfs_tmp;
    its(i) = it;
    irs(i) = ir;
end

% Plot results
figure
subplot(2,1,1)
semilogx(densities,maxq_qfs,'o--')
xlabel('n_e (cm^{-3})')
ylabel('max q/q_{fs}')

subplot(2,2,3)
semilogx(densities,irs,'o--')
xlabel('n_e (cm^{-3})')
ylabel('radius of peak')

subplot(2,2,4)
semilogx(densities,its,'o--')
xlabel('n_e (cm^{-3})')
ylabel('time of peak')

%% Sub functions

function [maxq_qfs,it,ir] = find_maxq_qfs(folder,nr,ntimesteps)
% For a particular simulation find the maximum q/qfs   

    q_qfs = zeros(nr,ntimesteps);
    for timestep=1:ntimesteps
        [q_qfs_tmp,x] = calc_q_qfs(folder,timestep,nr);
        q_qfs(:,timestep) = q_qfs_tmp;
    end
    [maxq_qfs,index] = max(q_qfs(:));
    [ir,it] = ind2sub(size(q_qfs),index);

    figure
    subplot(1,2,1)
    plot(x,q_qfs)
    xlabel('x')
    ylabel('q/qfs')
    title(folder)

    subplot(1,2,2)
    imagesc(x,1:ntimesteps,q_qfs')
    xlabel('x')
    ylabel('t')

end

function [q_qfs,x] = calc_q_qfs(folder,timestep,nr)
% For a particular timestep of a simulation, calculate the radial profile of q/qfs
    e = 1.60e-19;
    me = 9.11e-31;
    global fileformat;

     % Load in full 2D data
    qx2d = readmatrix(sprintf([folder,'/',fileformat],'qx',timestep));
    ne2d = readmatrix(sprintf([folder,'/',fileformat],'ne',timestep));
    Te2d = readmatrix(sprintf([folder,'/',fileformat],'Te',timestep));
    x2d = readmatrix(sprintf([folder,'/',fileformat],'x',timestep));

    % Take 1D lineouts through the center
    % Later you could swap this for a radial average
    qx = qx2d(:,1+floor(nr/2));
    ne = ne2d(:,1+floor(nr/2));
    Te = Te2d(:,1+floor(nr/2));
    x = x2d(:,1+floor(nr/2));

    qfs = ne.*(e*Te).^1.5/sqrt(me); % qfs = ne*e*Te*vth, vth=sqrt(e*Te/me)
    q_qfs = qx./qfs;

end