function [amps] = concs2amps(concs, fid_size)

%{
    Helper function to turn quantitative concentrations into amplitudes for
    AMARES so that the math works out. 
%}

concs(2) = concs(2) + 15;    % Add in natural abundance HDO

% Get to aucs
tr = 209;      % ms
fa = 51;       % deg
t1_d7g = 50;   % ms
t1_hdo = 250;  % ms   <-- approximate values for in vivo
sf_d7g = (1-exp(-tr/t1_d7g)) / (1-exp(-tr/t1_d7g)*cosd(fa));
sf_hdo = (1-exp(-tr/t1_hdo)) / (1-exp(-tr/t1_hdo)*cosd(fa));

% Arbitrarily choose that 1 steady state AUC unit is equal to 1 mM for simulation
aucs = [ concs(1) * 7 * sf_d7g / sf_hdo,...
         concs(2)
];
amps = aucs * fid_size;
amps(1) = amps(1) / 1.87; % Normalization factor for homebrew Glc spectral shape so that AUC(1) = AMP(1) like HDO peak

end