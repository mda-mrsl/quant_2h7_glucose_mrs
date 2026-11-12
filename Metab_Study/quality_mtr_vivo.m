close all;
clear;
clc;

addpath('../BrukerIO');

data_dirs = {'InVivo_Control_1', 'InVivo_DAOY_1',...
             'InVivo_Control_2', 'InVivo_DAOY_2',...
             'InVivo_Control_3', 'InVivo_DAOY_3',...
             'InVivo_Control_4', 'InVivo_DAOY_4',...
             'InVivo_Control_5', 'InVivo_DAOY_5'}; 

figure('Position',[680,173,578,705]);
t = tiledlayout(5,2, 'TileSpacing','tight', 'Padding','tight');
% n_avgs = 150; % Use this to quantify the SNR since this is avgs used in paper
n_avgs = 450; % Use this to quantify linewidth for more faithful meas of HHFW
snrs = zeros(length(data_dirs),1);
widths = zeros(length(data_dirs),1);
for i = 1:length(data_dirs)

    % Read in and transform the data
    data_dir = fullfile('../Raw_Data/', data_dirs{i});
    meth = readBrukerHeader( fullfile(data_dir,'method') );
    raw = readBrukerFid( fullfile(data_dir) );
    raw = reshape(raw, [meth.PVM_DigNp,meth.PVM_NRepetitions]).';
    raw = reshape(raw, n_avgs,[],meth.PVM_DigNp);
    raw = squeeze( mean(raw, 1) );
    fid = [raw(1, meth.PVM_DigShift:end), zeros(1,meth.PVM_DigShift-1)];
    spec = abs( fftshift(fft(fid)) );
    ppm_ax = linspace(-meth.PVM_SpecSW/2, meth.PVM_SpecSW/2, meth.PVM_DigNp);
    hz_ax = linspace(-meth.PVM_SpecSWH/2, meth.PVM_SpecSWH/2, meth.PVM_DigNp);

    % Calculate data quality metrics
    sig = max( spec );
    nois_width = 25;
    noise = std( spec(1:nois_width), [], 'all' );
    % noise = std( spec(end-nois_width:end), [], 'all' );
    snr = sig / noise / sqrt(2-pi/2);
    [fwhm_ppm, left, right, ~] = hhfw(spec, ppm_ax);
    [fwhm, ~,~,~] = hhfw(spec, hz_ax);
    snrs(i) = snr;
    widths(i) = fwhm;    

    % Plotting
    nexttile; 
    plot(ppm_ax, spec, 'k-');
    hold on;
    plot(left(1), right(1), 'ro');
    plot(left(2), right(2), 'ro');
    hold off;
    grid on; 
    xlim([ppm_ax(1),ppm_ax(end)]);
    set(gca, 'XDir','reverse');
    text_anot = sprintf('FWHM: %.2f Hz\npSNR: %.2f', fwhm, snr);
    text(0.98,0.8, text_anot, 'Units','normalized', 'HorizontalAlignment','right');

end

fprintf('In Vivo SNRs: %.2f +- %.2f\n',...
    mean(snrs,'all'),std(snrs,[],'all') );

fprintf('In Vivo Linewidths: %.2f +- %.2f\n',...
    mean(widths,'all'),std(widths,[],'all') );

fprintf('\n');