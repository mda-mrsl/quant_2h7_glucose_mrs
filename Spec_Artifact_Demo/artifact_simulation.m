clear;
close all;

addpath('../OXSA');
startup;

addpath('../BrukerIO');
% addpath('./constr_spec_dummy');
addpath('./constr_spec_mod_e');

%{
    November 6th 2025
    
Run simulation for panel B and save result to make Figure 1 plotting faster.

Spits out a file called artifact_sim.mat which saves spectra and kinetic curves.
%}


tic;
fprintf('\nBeginning simulation...\n');


%% Run simulation for Panel B
% % Assume kinetics in with units of concentration
% taxis = -3:.75:60;
% assumed_d7g = 5 *exp(-0.005*taxis);
% assumed_hdo = taxis / 60 * 14.5;
% assumed_d7g( taxis<0 ) = 0;
% assumed_hdo( taxis<0 ) = 0;
% assumed_kinetics = [assumed_d7g; assumed_hdo];

% Draw out the assumed concentration kinetics
taxis = (0: 1 :59).';
taxis = taxis - 3; 
%       m     mu     kve   kg   vb
k = [  7.5,  0.01, 5/60, 3/60, 0.6 ];  % Values from typical in vivo acquisition
assumed_kinetics = dummy( k, taxis );
figure('Name','Assume Kinetics', 'Position',[17.8, 702.6, 560, 268.8]);
fontsize = 15;
plot(taxis, assumed_kinetics(1,:), 'gx', 'DisplayName','[Glc]', 'LineWidth',1);
hold on;
plot(taxis, assumed_kinetics(2,:), 'bx', 'DisplayName','[HDO]', 'LineWidth',1.2);
hold off;
xlabel('Time (min)', 'FontSize',fontsize);
ylabel('Concentration (mM)', 'FontSize',fontsize);
xlim([taxis(1),taxis(end)]);
grid on;


% Set parameters for AMARES spectral fitting and stuff
SW = 20; % ppm
fid_size = 128;
ppm_ax = linspace(-SW/2,SW/2,fid_size) + 4.7;
parms.imagingFrequency = 46.1;  % MHz
parms.dwellTime = 1/(SW*parms.imagingFrequency);
parms.samples = fid_size;
parms.beginTime = 0;
parms.timeAxis = taxis; 
parms.ppmAxis = ppm_ax;

% Synthesize noiseless spectra
width = 50;
assumed_fids = zeros( length(taxis),fid_size );
assumed_specs = zeros( length(taxis),fid_size );
ind_assumed_specs = zeros( 2,length(taxis),fid_size );
for t=1:length(taxis)
    concs = assumed_kinetics(:,t);
    amps = concs2amps(concs, width); 
    fprintf('\n\n');
    pk = perturbed_GlcMod(amps, width, 0);
    
    [modelFid, ~] = AMARES.makeInitialValuesModelFid(pk, parms, 'sumMultiplets',true);
    modelSpec = fftshift( fft(modelFid) );
    assumed_fids(t,:) = modelFid;
    assumed_specs(t,:) = modelSpec;

    pk_thin = perturbed_GlcMod(amps, 20, 0);
    [~, modelFids] = AMARES.makeInitialValuesModelFid(pk_thin, parms, 'sumMultiplets',true);
    ind_assumed_specs(:,t,:) = fftshift( fft(modelFids,[],1),1 ).';
end
ind_assumed_specs = ind_assumed_specs(end:-1:1,:,:);
% ind_assumed_specs = fftshift( fft(modelFids,[],1),1 ).';

% sf_hdo = 0.78; % <-- Close to the value of in vivo acquisition 
% na_conc = 11;  % mM <-- Close enough. Just assume it again later
% na_auc = 11.3; % arb <-- Close to fitted value from in vivo data 
% d7g_aucs = assumed_d7g * 7 / sf_hdo * (na_auc/na_conc);
% hdo_aucs = (assumed_hdo+na_conc) * (na_auc/na_conc);

% % Translate assumed kinetics into spectra
% ppm_ax = linspace(-2,10,128);
% %           HDO:Loc,T2s  D7G:Loc,T2s
% spec_parms = [4.8052,4.7122, 3.7159,0.3995];
% amps = reshape([hdo_aucs;d7g_aucs], 1,[]); % Splice these two arrays together
% specs = modded_spec([spec_parms, amps], ppm_ax, taxis);
% temp_parms = spec_parms;
% temp_parms(2) = 7;
% temp_parms(4) = 1;  % Thin out the peaks to make them visible
% [~, ind_assumed_specs] = modded_spec([temp_parms, amps], ppm_ax, taxis);
% assumed_specs = specs;

% Add a little bit of noise to simulation
% mu = 0;
% snr = 35;
% sigma = max(abs(assumed_specs),[],'all')/snr;
% spec_noise = normrnd(mu, sigma, size(assumed_specs));
% noisy_specs = abs(assumed_specs + spec_noise);

% Add a little bit of noise to the FIDs
mu = 0; 
snr = 60;
sigma = max(abs(assumed_fids),[],'all') / snr;
real_noise = normrnd( mu, sigma/sqrt(2), size(assumed_fids));
imag_noise = normrnd( mu, sigma/sqrt(2), size(assumed_fids));
noisy_fids = assumed_fids + real_noise + 1j*imag_noise;
noisy_specs = fftshift( fft(noisy_fids,[],2),2 );


%% Perform a naive fit to assumed spectra
oxsa_fits = zeros( length(taxis),fid_size );
oxsa_amps = zeros( length(taxis),2 );
oxsa_concs = zeros( length(taxis),2 );
for t=1:length(taxis)
    [fitResults, fitStatus, figureHandle, CRBResults] = AMARES.amaresFit(noisy_fids(t,:).', parms, pk, 0, 'quiet',true);
    xFit = fitStatus.xFit;
    [modelFid,~,~]= AMARES.makeModelFidAndJacobianReIm(fitStatus.xFit, fitStatus.constraintsCellArray,...
        parms.beginTime, parms.dwellTime, parms.imagingFrequency, parms.samples, 'complexOutput',true, 'sumMultiplets',true);
    oxsa_fits(t,:) = modelFid;
    oxsa_amps(t,:) = [fitResults.amplitude(3), fitResults.amplitude(1)];  % Only the 2nd entry in the multiplet has ampl factor of 1
    oxsa_concs(t,:) = amps2concs(oxsa_amps(t,:), oxsa_amps(1,2));
end
oxsa_specs = fftshift( fft(oxsa_fits,[],2),2 );
fit_specs = oxsa_specs;
oxsa_concs = oxsa_concs';
cntl_kinetics = oxsa_concs;
cntl_specs = fit_specs;


% [n_specs,~] = size(specs);
% n_fits = 5;
% jbopts = optimset('display','off');
% guess = [4.7,5,   3.8,0.3];
% lb    = [4.6,1,   3.5,0.05]; 
% ub    = [4.9,200, 3.9,50];
% guess = [guess(:)', 20*ones(1,n_specs*2)];
% lb    = [lb(:)',      zeros(1,n_specs*2)];
% ub    = [ub(:)',   999*ones(1,n_specs*2)];
% bestresid = Inf; 
% for i=1:n_fits
%     fprintf('\t%d / %d\n', i,n_fits);
%     p0 = guess*10 .* rand(size(guess));
%     [fits, resid] = lsqnonlin(@(x) hdo_glc_spec(x, ppm_ax, taxis, specs),...
%         p0, lb, ub, jbopts);
%     if resid < bestresid
%         bestresid = resid;
%         bestfits = fits;
%     end
% end
% popt = bestfits;
% 
% hdos = popt(5:2:end);
% d7gs = popt(6:2:end);
% [fit_specs] = hdo_glc_spec([spec_parms, amps], ppm_ax, taxis);
% cntl_specs = fit_specs;

% Translate fitted spectra back into kinetic curves
% fit_d7g = d7gs./na_auc * sf_hdo * na_conc / 7;
% fit_hdo = hdos./na_auc * na_conc;
% fit_hdo = fit_hdo - na_conc;
% cntl_kinetics = [fit_d7g; fit_hdo];

% Fit a kinetic model to the data to see what happens
n_fits = 20;
jbopts = optimset('display','off');
%           m     mu     kve   kg   vb
guess = [  7.5,  0.01, 5/60, 3/60, 0.6 ];  % Values from typical in vivo acquisition
% guess = [3, .006, 0.2];
lb    = [0,    0,   0,     0,  0.001]; 
ub    = [Inf, Inf, Inf,   Inf,    1];
bestresid = Inf; 
fprintf('Beginning kinetic fitting...\n');
for i=1:n_fits
    fprintf('\t%d / %d\n', i,n_fits);
    p0 = guess .* rand(size(guess));
    [fits, resid] = lsqnonlin(@(x) dummy_obj(x, taxis, cntl_kinetics),...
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
fig = figure('Name','OXSA Fits', 'Position',[1265, 565, 560, 420]);
plot_spectra(fig, abs(noisy_specs), ppm_ax, abs(fit_specs));
 

%% Do a little constrained reconstruction to show that the solution works
t_inj = 0.5;
[~,constr_specs, constr_fits,~,~, constr_popt,constr_popt_key] = ...
    constr_recon_dummy(noisy_specs, taxis, ppm_ax, 1, t_inj, n_fits);
fig5 = figure('Name','Perform spectral-kinetic fitting', 'Position',[617.8, 49.8, 560, 419.2]);
plot_spectra(fig5, abs(noisy_specs), ppm_ax, abs(constr_specs))

% Cheeky little display #2
% verbose = 0;
% t_inj = 0.5;
% [~,constr_specs, constr_fits,~,~, constr_popt,constr_popt_key] = ...
%         constr_recon_dummy(abs(noisy_specs), taxis, ppm_ax, verbose, t_inj, n_fits);
% fig = figure('Name','Constr. Recon', 'Position',[1267, 63, 560, 420]);
% plot_spectra(fig, abs(assumed_specs), ppm_ax, abs(constr_specs))


%% Write data to disk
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
