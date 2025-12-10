function out = my_laplacian(in)
  out = -in ...
      + .20*(circshift(in,[ 1, 0]) + circshift(in,[-1, 0])  ...
      +      circshift(in,[ 0, 1]) + circshift(in,[ 0,-1])) ...
      + .05*(circshift(in,[ 1, 1]) + circshift(in,[-1, 1])  ...
      +      circshift(in,[-1,-1]) + circshift(in,[ 1,-1]));
end



% Reaction Rates 
% (Experimentally-based on Loose et al. (2008, 2011), Vecchiarelli et al. (2016))

% MinDE Diffusionnnn
Dm = 1.0;     % MinD on memb
De = 0.5;     % MinE on memb


k_on = 0.02;      % MinD attachment/feed rate
k_e = 1.0;         % MinE binding strength (same for both)
k_off1 = 0.054 * 1;  % MinE-His 10% slower
k_off2 = 0.054 * 2;  % His-MinE normal


% Gird
width = 128;

% Time steps
dt = 0.25;
stoptime = 5000;

function [t, d, de1, de2] = initial_conditions(n)
  t = 0;
  % Start with MinD everywhere!!
  d = ones(n);
  
  % Both MinE-His and His-MinE start with seed spots
  de1 = zeros(n);
  de2 = zeros(n);
  
  de1(51:60, 51:70) = 0.7;
  de1(61:80, 71:80) = 0.7;
  
  de2(51:60, 51:70) = 0.3;
  de2(61:80, 71:80) = 0.3;
end

[t, d, de1, de2] = initial_conditions(width);

axes('Position',[0 0 1 1])
axis off

% Show MinD like in microscopy experimentss
hi = image(d);
hi.CDataMapping = 'scaled';
colormap('winter'); %so it looks like GFP! :)

% T I M E S T A M P
ht = text(3, width-3, 'Time = 0');
ht.Color = [0 1 1];
ht.FontSize = 14;
ht.FontWeight = 'bold';
drawnow

targetframerate = 24;
frametime = 1/(24*60*60*targetframerate);
nextframe = now + frametime;
tic
nframes = 1;

while t < stoptime
    % Total MinE-MinD 
    de_total = de1 + de2;
    
    % MinD dynamics
    anew = d + (Dm * my_laplacian(d) ...
                - k_e * (d .* de_total.^2) ...
                + k_on * (1 - d)) * dt;
    
    % MinE-His - MinD (regular dissociation)
    de1_new = de1 + (De * my_laplacian(de1) ...
                     + k_e * (d .* de1.^2) ...
                     - (k_off1 + k_on) * de1) * dt;
    
    % His-MinE - MinD complex (faster dissociation)
    de2_new = de2 + (De * my_laplacian(de2) ...
                     + k_e * (d .* de2.^2) ...
                     - (k_off2 + k_on) * de2) * dt;
    
    d = anew;
    de1 = de1_new;
    de2 = de2_new;
    
    hi.CData = de1 + de2;
    t = t + dt;
    ht.String = ['Time = ' num2str(t)];
    if now > nextframe
        drawnow
        nextframe = now + frametime;
    end
    % older worse loading --
    % nframes = nframes+1;
    % ht.String = ['Time = ' num2str(t, '%.1f')];
    % drawnow limitrate
    % nframes = nframes + 1;
end

delta = toc;
disp([num2str(nframes) ' frames in ' num2str(delta) ' seconds']);