function out = my_laplacian(in)
  out = -in ...
      + .20*(circshift(in,[ 1, 0]) + circshift(in,[-1, 0])  ...
      +      circshift(in,[ 0, 1]) + circshift(in,[ 0,-1])) ...
      + .05*(circshift(in,[ 1, 1]) + circshift(in,[-1, 1])  ...
      +      circshift(in,[-1,-1]) + circshift(in,[ 1,-1]));
end

% Diffusion rates!
Dm = 1.0;     % MinD on memb
De = 0.5;     % MinE on memb


k_on = 0.02;      % MinD attachment/feed rate
k_e = 1.0;         % MinE binding strength (same for both)
k_off = 0.054;  % MinE-His


% Grid
width = 128;

% Time step
dt = 0.25;
stoptime = 5000;

function [t, d, de] = initial_conditions(n)
  t = 0;
  % Start with MinD everywhere!!
  d = ones(n);
  
  % MinE-MinD complex @ seed place
  de = zeros(n);
  de(51:60, 51:70) = 1;
  de(61:80, 71:80) = 1;
end

[t, d, de] = initial_conditions(width);

axes('Position',[0 0 1 1])
axis off

% IMAGEE
hi = image(d);  % Show MinD 
hi.CDataMapping = 'scaled';
colormap('winter'); %so it looks like GFP :)

% Timestamp!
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
    % MinDE equations~~
 
    anew = d + (Dm * my_laplacian(d) ...
                - k_e * (d .* de.^2) ...
                + k_on * (1 - d)) * dt;
    
    bnew = de + (De * my_laplacian(de) ...
                 + k_e * (d .* de.^2) ...
                 - (k_off + k_on) * de) * dt;
    
    d = anew;
    de = bnew;
    
    hi.CData = de;
    t = t + dt;
    ht.String = ['Time = ' num2str(t, '%.1f')];
    drawnow limitrate
    nframes = nframes + 1;
end

delta = toc;
disp([num2str(nframes) ' frames in ' num2str(delta) ' seconds']);