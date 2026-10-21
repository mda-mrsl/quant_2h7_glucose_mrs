close all;
clear; 
clc; 

addpath('C:\Users\rboyce\OneDrive - Inside MD Anderson\Documents\Scientific_Projects\h2_spectr_modeling\Expmts\AMARES_Prelim\OXSA');
startup;


% Just a test to figure out the conversion between AUC and amplitude for
% AMARES. 

% Linewidth parameter should not affect the AUC if AMARES isn't normalizing <-- check this

% Amplitude should be proportional to signal AUC

% Set parameters for AMARES spectral fitting and stuff
SW = 20; % ppm
fid_size = 128;
ppm_ax = linspace(-SW/2,SW/2,fid_size) + 4.7;
parms.imagingFrequency = 46.1;  % MHz
parms.dwellTime = 1/(SW*parms.imagingFrequency);
parms.samples = fid_size;
parms.beginTime = 0;
parms.ppmAxis = ppm_ax;


%% Verify that linewidth doesn't affect spectrum AUC
lines = 5: 5 :50;
aucs = zeros( length(lines),1 );
for i=1:length(lines)
    width = lines(i);
    amps = [0,1];
    pk = perturbed_GlcMod(amps, width, 0);
    [modelFid, ~] = AMARES.makeInitialValuesModelFid(pk, parms, 'sumMultiplets',true);
    spec = real( fftshift( fft(modelFid) ) );
    aucs(i) = sum(spec, 'all');
end

figure('Position',[254.6, 236.2, 899.2, 420]);
tiledlayout(1,3, 'TileSpacing','tight', 'Padding','tight');
nexttile;
plot(lines, aucs, 'ko-', 'LineWidth',1.25);
xlabel('AMARES LineWidth'); 
ylabel('Spectrum AUC');
ylim([0,1.5*max(aucs)]);
xlim([min(lines)-5, max(lines)+5]);
text(5,0.75*max(aucs), 'Linewidth doesnt change real AUC');
grid on; 


%% Verify linearity of AUC with spectrum amplitude. Find the factor. 
hdo_amps = 1: 1 :10;
aucs = zeros( length(hdo_amps),1 );
for i=1:length(hdo_amps)
    hdo_amp = hdo_amps(i);
    amps = [0,hdo_amp];
    pk = perturbed_GlcMod(amps, width, 0);
    [modelFid, ~] = AMARES.makeInitialValuesModelFid(pk, parms, 'sumMultiplets',true);
    spec = real( fftshift( fft(modelFid) ) );
    aucs(i) = sum(spec, 'all');
end

nexttile;
plot(hdo_amps, aucs, 'ko-', 'LineWidth',1.25);
hold on;
plot(hdo_amps, hdo_amps*fid_size, 'r--', 'LineWidth',1);
xlabel('AMARES HDO Amplitude');
ylabel('Real AUC')
ylim([0,1.5*max(aucs)]);
xlim([min(hdo_amps)-1, max(hdo_amps)+1]);
text(1,1.25*max(aucs), 'AUC = Ampl * FID Pnts');
grid on;


%% Check what the AUC correction factor is between HDO and the Glc spectrum
glc_amp = 0.5: 0.5 :5;
ratios = zeros( length(glc_amp),2 );
for i=1:length(glc_amp)
    width = glc_amp(i);
    amps = [glc_amp(i),0];
    pk = perturbed_GlcMod(amps, width, 0);
    [~, modelFids] = AMARES.makeInitialValuesModelFid(pk, parms, 'sumMultiplets',true);
    specs = real( fftshift( fft(modelFids,[],1),1 ) );
    ratios(i,:) = sum(specs,1);
end
ratios = ratios(:,2);

cor_factor = ratios(2) / fid_size;

nexttile;
plot(glc_amp, ratios, 'ko-', 'LineWidth',1.25);
hold on;
plot(glc_amp, glc_amp*cor_factor*fid_size, 'r--', 'LineWidth',1);
xlabel('AMARES Glc Amplitude');
ylabel('AUC_G');
ylim([0,1.5*max(ratios)]);
xlim([min(glc_amp)-.5, max(glc_amp)+.5]);
grid on;
eq = sprintf('AUC_G = %.4f * Ampl_G * FID Pnts', cor_factor);
text(0.5,1.25*max(ratios), eq);

