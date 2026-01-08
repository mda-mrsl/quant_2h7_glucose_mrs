close all;
clear;
clc;

figure2;

r2s = 0.1;
% r2s = 2.983;
beta_frac = 0;
x = [0, r2s,4.7, 1,0];
ampl = [1,1];
[~, ind_peaks] = single_spec(x, ampl, ppm_ax);

figure('Position',[200, 206, 667, 630]);
% plot(ppm_ax, ind_peaks(1,:)*sf_d7g, 'g-');
plot(ppm_ax, ind_peaks(1,:), 'g-');
hold on;
% plot(ppm_ax, ind_peaks(2,:)*sf_hdo, 'b-');
plot(ppm_ax, ind_peaks(2,:), 'b-');
hold off;
set(gca, 'XDir','reverse');
xlabel('PPM', 'FontSize',12);
xlim([0,10]);

d7g_auc = sum(ind_peaks(1,:));
hdo_auc = sum(ind_peaks(2,:));

fprintf('Glc. AUC: %.2f\nHDO  AUC: %.2f\nRatio: %.2f\n', d7g_auc, hdo_auc, d7g_auc/hdo_auc);


%{
% Subtract NA HDO from D7G spectra to see what happens
figure2;

% figure;
figure('Position', [192, 238, 670, 569]);
tiledlayout(2,2, 'TileSpacing','tight', 'Padding','tight');
fontsize = 15;
nexttile;
hold on;
plot(ppm_ax, nmr_specs(1,:), 'k-');
xlim([-2,10])
ylim([0,1]);
ax = gca;
ax.XDir = 'reverse';
title('NA Background', 'FontSize',fontsize);

nexttile;
plot(ppm_ax, nmr_specs(end,:), 'k-');
xlim([-2,10])
ylim([0,1]);
ax = gca;
ax.XDir = 'reverse';
title('HDO+Glc', 'FontSize',fontsize);

nexttile([1,2]);
plot(ppm_ax, nmr_specs(end,:)-nmr_specs(1,:), 'k-');
xlim([-2,10])
ylim([-0.2,1]);
ax = gca;
ax.XDir = 'reverse';
grid on;
title('Background Subtracted Spectrum', 'FontSize',fontsize);

%}