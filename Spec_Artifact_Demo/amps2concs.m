function [concs] = amps2concs(amps, na_amp)

%{
    Helper function to turn quantitative amplitudes into concentrations for
    AMARES so that the math works out. 
%}

na_conc = 15;

% Get to aucs
tr = 209;      % ms
fa = 51;       % deg
t1_d7g = 50;   % ms
t1_hdo = 250;  % ms   <-- approximate values for in vivo
sf_d7g = (1-exp(-tr/t1_d7g)) / (1-exp(-tr/t1_d7g)*cosd(fa));
sf_hdo = (1-exp(-tr/t1_hdo)) / (1-exp(-tr/t1_hdo)*cosd(fa));

amps(1) = amps(1) * 1.87; % Normalization factor for homebrew Glc spectral shape so that AUC(1) = AMP(1) like HDO peak

auc2conc_factor = na_conc / na_amp;
concs = [ amps(1) / 7 / sf_d7g * sf_hdo * auc2conc_factor,...
          amps(2) * auc2conc_factor ];
concs(2) = concs(2) - 15;

end