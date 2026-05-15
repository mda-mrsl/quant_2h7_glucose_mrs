clear;
close all;
addpath('../BrukerIO');
addpath('./constr_spec_dummy');

%{
    November 6th 2025
    
Run simulation for panel B and save result to make Figure 1 plotting faster.

Spits out a file called artifact_sim.mat which saves spectra and kinetic curves.
%}


tic;
fprintf('\nBeginning simulation...\n');


%% Run simulation for Panel B
% Assume kinetics in with units of concentration
taxis = -3:.75:60;
assumed_d7g = 5 *exp(-0.005*taxis);
assumed_hdo = taxis / 60 * 14.5;
assumed_d7g( taxis<0 ) = 0;
assumed_hdo( taxis<0 ) = 0;
assumed_kinetics = [assumed_d7g; assumed_hdo];


% Convert kinetics from concentration to signal AUCs. Assume T1 weighting for glucose
sf_hdo = 0.78; % <-- Close to the value of in vivo acquisition 
na_conc = 11;  % mM <-- Close enough. Just assume it again later
na_auc = 11.3; % arb <-- Close to fitted value from in vivo data 
d7g_aucs = assumed_d7g * 7 / sf_hdo * (na_auc/na_conc);
hdo_aucs = (assumed_hdo+na_conc) * (na_auc/na_conc);


% Translate assumed kinetics into spectra
ppm_ax = linspace(-2,10,128);
%           HDO:Loc,T2s  D7G:Loc,T2s
spec_parms = [4.8052,4.7122, 3.7159,0.3995];
amps = reshape([hdo_aucs;d7g_aucs], 1,[]); % Splice these two arrays together
specs = modded_spec([spec_parms, amps], ppm_ax, taxis);
temp_parms = spec_parms;
temp_parms(2) = 7;
temp_parms(4) = 1;  % Thin out the peaks to make them visible
[~, ind_assumed_specs] = modded_spec([temp_parms, amps], ppm_ax, taxis);
assumed_specs = specs;

% Add a little bit of noise to simulation
mu = 0;
snr = 50;
sigma = max(abs(specs),[],'all')/snr;
spec_noise = normrnd(mu, sigma, size(specs));
specs = abs(specs + spec_noise);
noisy_specs = specs;


%% Perform a naive fit to assumed spectra
[n_specs,~] = size(specs);
n_fits = 5;
jbopts = optimset('display','off');
guess = [4.7,5,   3.8,0.3];
lb    = [4.6,1,   3.5,0.05]; 
ub    = [4.9,200, 3.9,50];
guess = [guess(:)', 20*ones(1,n_specs*2)];
lb    = [lb(:)',      zeros(1,n_specs*2)];
ub    = [ub(:)',   999*ones(1,n_specs*2)];
bestresid = Inf; 
for i=1:n_fits
    fprintf('\t%d / %d\n', i,n_fits);
    p0 = guess*10 .* rand(size(guess));
    [fits, resid] = lsqnonlin(@(x) hdo_glc_spec(x, ppm_ax, taxis, specs),...
        p0, lb, ub, jbopts);
    if resid < bestresid
        bestresid = resid;
        bestfits = fits;
    end
end
popt = bestfits;

hdos = popt(5:2:end);
d7gs = popt(6:2:end);
[fit_specs] = hdo_glc_spec([spec_parms, amps], ppm_ax, taxis);
cntl_specs = fit_specs;

% Translate fitted spectra back into kinetic curves
fit_d7g = d7gs./na_auc * sf_hdo * na_conc / 7;
fit_hdo = hdos./na_auc * na_conc;
fit_hdo = fit_hdo - na_conc;
cntl_kinetics = [fit_d7g; fit_hdo];

% Fit a kinetic model to the data to see what happens
n_fits = 10;
jbopts = optimset('display','off');
guess = [3, .006, 0.2];
lb    = [0,    0,   0]; 
ub    = [Inf, Inf, Inf];
bestresid = Inf; 
fprintf('Beginning kinetic fitting...\n');
for i=1:n_fits
    fprintf('\t%d / %d\n', i,n_fits);
    p0 = guess*10 .* rand(size(guess));
    [fits, resid] = lsqnonlin(@(x) dummy_obj(x, taxis, [fit_d7g;fit_hdo]),...
        p0, lb, ub, jbopts);
    if resid < bestresid
        bestresid = resid;
        bestfits = fits;
    end
end
popt = bestfits;
[cntl_fits] = dummy(popt, taxis);
cntl_popt = popt;

% Cheeky little display #1
fig = figure('Name','Test plots', 'Position',[1265, 565, 560, 420]);
plot_spectra(fig, abs(specs), ppm_ax, abs(fit_specs));
 

%% Do a little constrained reconstruction to show that the solution works
% Cheeky little display #2
verbose = 0;
t_inj = 0;
% Note: this does not take the HDO_SF into account right now
[~,constr_specs, constr_fits,~,ppm_ax, constr_popt,constr_popt_key] = ...
        constr_recon_dummy(specs, taxis, ppm_ax, verbose, t_inj, n_fits);
fig = figure('Name','Constr. Recon', 'Position',[1267, 63, 560, 420]);
plot_spectra(fig, specs, ppm_ax, abs(constr_specs))

elapsed_time = toc;
fprintf('Finished! Saving data. Total runtime: %.2f min\n\n', elapsed_time/60);

save('artifact_sim.mat',...
    'taxis', 'ppm_ax', 'assumed_specs', 'assumed_kinetics', 'ind_assumed_specs', 'noisy_specs', ...
    'cntl_specs', 'cntl_kinetics', 'cntl_fits', 'cntl_popt',...
    'constr_specs', 'constr_fits', 'constr_popt', 'constr_popt_key');


%% Objective function for kinetic fitting
function [resid] = dummy_obj(vec, taxis, concs)
    resid = dummy(vec, taxis) - concs; 
    resid = resid(:);
end
