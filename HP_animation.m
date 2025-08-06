%==========================================================================
%File loads up x_run_details.txt which holds information about the tmporal
%and spatial resolution of the run. This data is then used to plot specific
%information about the plaasma
%The data is also converted to SI units by loading up the file
%==========================================================================

%load data about resolution and declare variables used for plotting========
%==========================================================================

clear;   %clear previous commands
baseFolder = '12T_on_omega';


ao = load(fullfile(baseFolder, 'achieved_outputs.txt'));


M = load(fullfile(baseFolder, 'x_run_details.txt'));   %the array M holds the information in x_run_details

    nx = M(1);       %the first element of M is the value of nx in the code
    ny = M(2);       %the first element of M is the value of ny in the code
    n  = ao(1);       %the number of outputs out putted by the code
    
%load data about the normalisations========================================
%==========================================================================
           

normalisers = load(fullfile(baseFolder, 'normalisations.txt'));

T_0         = normalisers(1);    %for temperature
n_0         = normalisers(2);    %for electron number density
lambda_0    = normalisers(3);    %for the mean free path
eovermtau_0 = normalisers(4);    %for the magnetic field

%make the vectors x and y which store the positions========================
%==========================================================================
 
for i = 1:1:nx
    x(i) = M(i+3);       %rows 1 to nx + 3 contain x position data
end

for i = 1:1:ny
    y(i) = M(i+nx+3);    %rows 1 to ny + nx + 3 contain y position data
end
   
%convert to microns========================================================

for i = 1:1:nx
    x(i) = (x(i) * lambda_0 ) / 1.0e-6;
end

for i = 1:1:ny
    y(i) = (y(i) * lambda_0 ) / 1.0e-6;
end

%load data to be plotted and convert to electron volts=====================
%==========================================================================
% 
% load Non_locality.txt;
% 
% N = Non_locality;      %N is an array holding the data we wish to plot

N = load(fullfile(baseFolder, 'HP_data.txt'));      %N is an array holding the data we wish to plot

for i = 1:1:ny*n        %loop across all the rows in N
    for j = 1:1:nx      %loop across all the columns in N
        N(i,j) = (N(i,j)*2*T_0) / 1.6021e-19;
    end
end

%plot data but check what kind of plot we need to do=======================
%==========================================================================

Xmax = x(nx);  %maximum dimension in x-direction is held in x(nx)
Ymax = y(ny);  %maximum dimension in y-direction is held in y(ny)

Xmin = x(1);   %minimum dimension in x-direction is held in x(1)
Ymin = y(1);   %minimum dimension in y-direction is held in y(1)

%find the maximum and minimum values=======================================

max = N(1,1);      %start searching for maximum value at cell N(1,1)
min = N(1,1);      %start searching for minimum value at cell N(1,1)

for i = 1:1:ny*n   %loop accross all the rows in N
    for j = 1:1:nx %loop accross all the columns in N
        if(N(i,j)>max)      %if a larger element has been found record it
            max = N(i,j);   
        elseif(N(i,j)<min)  %if a smaller element has been found record it
            min = N(i,j);
        end
    end
end

maximum = max
minimum = min
       figure;     
if(ny == 1)        %if we are in 1-D in x 
    i=1; 
    for j = 1:1:n   %rows 1 to n in steps of 1
        %figure
        plot(x(1:1:nx),N(j,1:1:nx),'-')
        axis([Xmin  Xmax  min  max])
        %hold all;
        F(i) = getframe;
        i=i+1;
    end
elseif(nx == 1)    %if we are in 1-D in y
     i=1; 
    for j = 1:1:n   %rows 1 to n*ny in steps of ny
        plot(y(1:1:ny),N((j-1)*ny+1:1:j*ny,1),'-')
        axis([Ymin  Ymax  min  max])
        %hold all;
        F(i) = getframe;
        i=i+1;
    end 
else               %if we are in 2-D
     i=1; 
     scrsz = get(0,'ScreenSize');
     %figure('Position',[scrsz(3)/10 scrsz(4)/4 4*scrsz(3)/5 scrsz(4)/2])
     %figure('Position',[3*scrsz(3)/10 scrsz(4)/4 2*scrsz(3)/5 scrsz(4)/2])
    for j = 1:1:n   %rows 1 to n*ny in steps of ny
          % pcolor(x,y,(N((j-1)*ny+1:j*ny,1:nx)))
          %  contourf(x,y,(N((j-1)*ny+1:j*ny,1:nx)))
         %    colormap(jet)
           surf(x,y,(N((j-1)*ny+1:j*ny,1:nx)))
            axis([Xmin  Xmax  Ymin  Ymax min  max])
          
         colorbar;          %adds colour bar to plots
        F(i) = getframe;
        i=i+1;
    end 
end


