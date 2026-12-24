close all;
clear;
clc;

addpath('../BrukerIO');

data_dir = '..\Raw_Data\NMR_Conc_Exp\';
scan = '8';

meth = readBrukerHeader( fullfile(data_dir,scan,'acqu') );
raw = readBrukerFid( fullfile(data_dir,scan) );
dig_shift = 77; 
raw = [raw(dig_shift:end); zeros(dig_shift-1,1)];
spec = abs( fftshift(fft(raw)) );
ppm_ax = linspace(-meth.SW/2, meth.SW/2, meth.TD/2) - 4.7;
hz_ax = linspace(-meth.SW_h/2, meth.SW_h/2, meth.TD/2) - 4.7;

[fwhm_ppm, left, right, ~] = hhfw(spec, ppm_ax);
[fwhm, ~,~,~] = hhfw(spec, hz_ax);
fprintf('Linewidth: %.2f Hz\n', fwhm);

sig = max(spec);
noise = std( [spec(1:100);spec(end-100:end)], [], 'all' );
snr = sig / noise / sqrt(2-pi/2);
fprintf('pSNR:      %.2f\n', snr);

figure;
plot(ppm_ax, spec, 'k-');
hold on;
plot(left(1), right(1), 'ro');
plot(left(2), right(2), 'ro');
hold off; 
xlim([-10,10]);
grid on;

fprintf('\n');