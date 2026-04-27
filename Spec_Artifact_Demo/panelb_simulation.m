clear;
close all;
addpath('../BrukerIO');
addpath('./constr_spec_dummy');

%{
    November 6th 2025
    
Run simulation for panel B and save result to make Figure 1 plotting faster.

Spits out a file called panelb_sim.mat which saves spectra and kinetic curves.
%}

n_fits = 3;
na_conc = 5; % Assumed concentration of natural abundance HDO (arb. units)
hdo_sf = 1; % Assumed steady state M0 of HDO

tic;
fprintf('\nBeginning simulation...\n');

%% Run simulation for Panel B
% Assume kinetics
taxis = -3:.75:60;
assumed_d7g = 7  *exp(-0.005*taxis);
assumed_hdo = taxis / 60 * 12;
assumed_d7g( taxis<0 ) = 0;
assumed_hdo( taxis<0 ) = 0;

% Translate assumed kinetics into spectra
ppm_ax = linspace(-2,10,128);
%         Noise  HDO:FWHM,Loc  D7G:R2*,Loc
spec_parms = [0,      2.5,4.7,     1.5,0];
% spec_parms = [0,      2.5,4.7,     2.0,0];
specs = zeros(length(taxis),length(ppm_ax));
for i =1:length(taxis) 
    hdo_eff = (assumed_hdo(i)+na_conc)*hdo_sf;  % Account for natural abundance and excitation saturation effects
    amps = [hdo_eff, assumed_d7g(i)];
    specs(i,:) = single_spec(spec_parms, amps, ppm_ax);
end

% Add a little bit of noise to simulation
mu = 0;
snr = 50;
sigma = max(specs,[],'all')/snr;
spec_noise = normrnd(mu, sigma, size(specs));
specs = abs(specs + spec_noise);


%% Perform a naive fit to assumed spectra
jbopts = optimset('display','off');
% guess = [ 1.5,4.7,  1.7, 3.5 ];
% lb    = [ .1,4.5,   0.1, 3.0];
% ub    = [ 5 ,4.9,   5.0, 3.9];
guess = [2.5,4.7,   1.5,  0];
lb    = [ .1,4.5,   0.1, -1];
ub    = [ 5 ,4.9,   5.0,  1];
% guess = [guess(:)', .5*ones(1,length(taxis)*2)];
temp = [assumed_hdo;assumed_d7g];
guess = [guess(:)', temp(:)'];
lb    = [lb(:)',      zeros(1,length(taxis)*2)];
ub    = [ub(:)',   75*ones(1,length(taxis)*2)];
bestresid = Inf;
for i = 1:n_fits
    p0 = guess*10 .* rand(size(guess));
    % [fits, resid] = lsqnonlin(@(x) double_l_spec_obj(0,ppm_ax,taxis, x, specs),...
    %     p0, lb, ub, jbopts);
    [fits, resid] = lsqnonlin(@(x) spec_obj(0,ppm_ax, taxis, x, specs),...
        p0, lb, ub, jbopts);
    if resid < bestresid
        bestresid = resid;
        bestfits = fits;
    end
    fprintf('\tFinished fit %d / %d\n', i,n_fits);
end
popt = bestfits;
% [fit_specs] = double_l_spec_obj(0,ppm_ax,taxis, popt);
[fit_specs] = spec_obj(0, ppm_ax, taxis, popt);

test_resid = fit_specs - specs;
test_resid = test_resid(:);

% Translate fitted spectra to kinetic curves
fit_hdo = popt(5:2:end);
fit_d7g = popt(6:2:end);
fit_hdo = fit_hdo/hdo_sf-na_conc;  % Account again for natural abundance and excitation saturation effects

% figure();
% plot(taxis, fit_d7g, 'g-');
% hold on;
% plot(taxis, fit_hdo, 'b-');
% hold off;

% Cheeky little display #1
fig = figure('Name','Test plots', 'Position',[1265, 565, 560, 420]);
plot_spectra(fig, specs, ppm_ax, fit_specs);
 

%% Do a little constrained reconstruction to show that the solution works
% Cheeky little display #2
verbose = 0;
t_inj = 0;
% Note: this does not take the HDO_SF into account right now
[~,constr_specs, constr_curves,~,ppm_ax, popt1,popt_key1] = ...
        constr_recon_dummy(specs, taxis, ppm_ax, verbose, t_inj, n_fits);
fig = figure('Name','Constr. Recon', 'Position',[1267, 63, 560, 420]);
plot_spectra(fig, specs, ppm_ax, constr_specs)

elapsed_time = toc;
fprintf('Finished! Saving data. Total runtime: %.2f min\n\n', elapsed_time/60);

save('panelb_sim.mat',...
    'taxis', 'ppm_ax', 'assumed_hdo','assumed_d7g',...
    'specs', 'fit_specs', 'fit_hdo', 'fit_d7g',...
    'constr_specs', 'constr_curves', 'popt1', 'popt_key1');

conflation_fig;
