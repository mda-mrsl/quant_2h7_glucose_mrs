close all;
clear;
clc;

%{
October 27, 2026

Script to analyze simulations from varying linewidth and noise.

%}

line_result = load('./lineVaryResult_20261026_122806.mat');
% noise_result = load('./noiseVaryResult_20261027_120314.mat');
noise_result = load('./noiseVaryResult_20261028_160408.mat');


%% Plot results of the linewidth simulation
figure('Name','Variable Linewidth', 'Position',[20, 121, 716, 780]);
t = tiledlayout(5,2, 'TileSpacing','tight', 'Padding','tight');
fontsize = 15;

for lineI = 1:length(line_result.linewidths)
    constr_mean = squeeze( mean( squeeze(line_result.out_constr_concs(lineI,:,:,:)), 1 ) );
    constr_var = squeeze( std( squeeze(line_result.out_constr_concs(lineI,:,:,:)), [], 1 ) );
    oxsa_mean = squeeze( mean( squeeze(line_result.out_oxsa_concs(lineI,:,:,:)), 1 ) );
    oxsa_var = squeeze( std( squeeze(line_result.out_oxsa_concs(lineI,:,:,:)), [], 1 ) );
       
    nexttile;
    hold on;
    plot(line_result.taxis, line_result.kinetics(1,:), 'gx', 'DisplayName','Assumed');
    plot(line_result.taxis, line_result.kinetics(2,:), 'bx');
    upper = oxsa_mean(1,:)+oxsa_var(1,:);
    lower = oxsa_mean(1,:)-oxsa_var(1,:);
    plot(line_result.taxis, oxsa_mean(1,:), 'g-');
    fill([line_result.taxis',fliplr(line_result.taxis')],[upper, fliplr(lower)], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
    upper = oxsa_mean(2,:)+oxsa_var(2,:);
    lower = oxsa_mean(2,:)-oxsa_var(2,:);
    plot(line_result.taxis, oxsa_mean(2,:), 'b-');
    fill([line_result.taxis',fliplr(line_result.taxis')],[upper, fliplr(lower)], 'b', 'FaceAlpha',0.3, 'EdgeColor','none' );
    hold off;
    grid on;
    xlim([line_result.taxis(1), line_result.taxis(end)]);
    ylim([0,30]);
    linewidth_label = sprintf('R_2* = %d (s^{-1})', line_result.linewidths(lineI));
    ylabel( linewidth_label, 'FontSize',fontsize/1.5, 'FontWeight','bold' );

    nexttile; 
    hold on;
    sim_data = plot(line_result.taxis, line_result.kinetics(1,:), 'gx', 'DisplayName','Assumed');
    assumed = plot(line_result.taxis, line_result.kinetics(2,:), 'bx', 'DisplayName','Sim Data');
    upper = constr_mean(1,:)+constr_var(1,:);
    lower = constr_mean(1,:)-constr_var(1,:);
    plot(line_result.taxis, constr_mean(1,:), 'g-');
    the_mean = plot(line_result.taxis, constr_mean(2,:), 'b-', 'DisplayName','Mean Fit Amp.');
    fill([line_result.taxis',fliplr(line_result.taxis')],[upper, fliplr(lower)], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
    upper = constr_mean(2,:)+constr_var(2,:);
    lower = constr_mean(2,:)-constr_var(2,:);
    fitted = fill([line_result.taxis',fliplr(line_result.taxis')],[upper, fliplr(lower)], 'b', 'FaceAlpha',0.3, 'EdgeColor','none', 'DisplayName','Mean \pm 1 SD' );
    hold off;
    grid on;
    xlim([line_result.taxis(1), line_result.taxis(end)]);
    ylim([0,30]);
end
xlabel(t, 'Time Since Injection (min)', 'FontSize',fontsize);
ylabel(t, 'Concentration (mM)', 'FontSize',fontsize);
nexttile(1);
title('Spectral Fitting Only', 'FontSize',fontsize);
ax2 = nexttile(2);
title('Spec-Kin Reconstruction', 'FontSize',fontsize);
legend(ax2, [assumed; the_mean; fitted], 'FontSize',fontsize/1.3, 'Location','northwest');


%% Plot results of the noise simulation
figure('Name','Variable Noise', 'Position',[810, 121, 716, 780]);
t = tiledlayout(5,2, 'TileSpacing','tight', 'Padding','tight');
fontsize = 15;

for noiseI = length(noise_result.snrs):-1:1
    constr_mean = squeeze( mean( squeeze(noise_result.out_constr_concs(noiseI,:,:,:)), 1 ) );
    constr_var = squeeze( std( squeeze(noise_result.out_constr_concs(noiseI,:,:,:)), [], 1 ) );
    oxsa_mean = squeeze( mean( squeeze(noise_result.out_oxsa_concs(noiseI,:,:,:)), 1 ) );
    oxsa_var = squeeze( std( squeeze(noise_result.out_oxsa_concs(noiseI,:,:,:)), [], 1 ) );
    
    nexttile; 
    hold on;
    sim_data = plot(noise_result.taxis, noise_result.kinetics(1,:), 'gx', 'DisplayName','Assumed');
    plot(noise_result.taxis, noise_result.kinetics(2,:), 'bx');
    % errorbar(taxis, constr_mean(1,:), constr_var(1,:), 'g--', 'LineWidth',1.9); 
    upper = constr_mean(1,:)+constr_var(1,:);
    lower = constr_mean(1,:)-constr_var(1,:);
    fill([noise_result.taxis',fliplr(noise_result.taxis')],[upper, fliplr(lower)], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
    upper = constr_mean(2,:)+constr_var(2,:);
    lower = constr_mean(2,:)-constr_var(2,:);
    fill([noise_result.taxis',fliplr(noise_result.taxis')],[upper, fliplr(lower)], 'b', 'FaceAlpha',0.3, 'EdgeColor','none' );
    hold off;
    grid on;
    xlim([noise_result.taxis(1), noise_result.taxis(end)]);
    ylim([0,30]);
    snr_label = sprintf('SNR = %d', noise_result.snrs(noiseI));
    ylabel( snr_label, 'FontSize',fontsize/1.5 );
    
    nexttile;
    hold on;
    sim_data = plot(noise_result.taxis, noise_result.kinetics(1,:), 'gx', 'DisplayName','Assumed');
    plot(noise_result.taxis, noise_result.kinetics(2,:), 'bx');
    upper = oxsa_mean(1,:)+oxsa_var(1,:);
    lower = oxsa_mean(1,:)-oxsa_var(1,:);
    fill([noise_result.taxis',fliplr(noise_result.taxis')],[upper, fliplr(lower)], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
    upper = oxsa_mean(2,:)+oxsa_var(2,:);
    lower = oxsa_mean(2,:)-oxsa_var(2,:);
    fill([noise_result.taxis',fliplr(noise_result.taxis')],[upper, fliplr(lower)], 'b', 'FaceAlpha',0.3, 'EdgeColor','none' );
    hold off;
    grid on;
    xlim([noise_result.taxis(1), noise_result.taxis(end)]);
    ylim([0,30]);
end
xlabel(t, 'Time Since Injection (min)', 'FontSize',fontsize);
ylabel(t, 'Concentration (mM)', 'FontSize',fontsize);
nexttile(1);
title('Spec-Kin Reconstruction', 'FontSize',fontsize);
nexttile(2);
title('OXSA Reconstruction', 'FontSize',fontsize);


%% Figure that shows that RSS remains comparably low in both cases. 
SW = 20; % ppm
fid_size = 128;
ppm_ax = linspace(-SW/2, SW/2, fid_size) + 4.7;
idx = [1, 6, 50, length(line_result.taxis)];  % Which time points to plot?
noiseI = 10;                 % Which set of random noise to plot?
lineI = 3;


figure('Name','Spec-Kin Residuals', 'Position',[-955, 591, 380, 310]);
t = tiledlayout(2,2, 'TileSpacing','tight', 'Padding','none');
noisy_specs = squeeze( line_result.out_noise_specs(lineI,noiseI, :,:) );  % Index 3 corresponds to SNR = 30
cntl_specs = squeeze( line_result.out_constr_fits(lineI,noiseI, :,:) );
taxis = line_result.taxis;
norm_factor = max(abs(noisy_specs), [], 'all');
noisy_specs = noisy_specs ./ norm_factor;
cntl_specs = cntl_specs ./ norm_factor;
for i=1:4
    nexttile;
    residual = abs(noisy_specs(idx(i),:)) - abs(cntl_specs(idx(i),:));
    plot( ppm_ax, abs(noisy_specs(idx(i),:)), 'k-', 'LineWidth',2, 'DisplayName','Sim. Data');
    hold on;
    plot( ppm_ax, abs(cntl_specs(idx(i),:)), 'r-', 'LineWidth',1, 'DisplayName','Spectral Fit' );
    plot( ppm_ax, residual, 'g-', 'LineWidth',0.75, 'DisplayName','Residual' );
    hold off;
    ax = gca;
    xlim([-2,10]);
    set(ax, 'XDir','reverse');
    ax.XTick = [];
    ax.YTick = [];
    ylim([-0.1,1.15]);
    time_note = sprintf('%d min', ceil(taxis(idx(i))));
    time_note = text(-1.75,1.075, time_note, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','right');
end
nexttile(1);
legend('FontSize',fontsize/1.5, 'Location','northwest', 'Position',[0.0150, 0.7527, 0.3737, 0.1806]);


figure('Name','OXSA Residuals', 'Position',[-566, 592, 380, 310]);
t = tiledlayout(2,2, 'TileSpacing','tight', 'Padding','none');
noisy_specs = squeeze( line_result.out_noise_specs(lineI,noiseI, :,:) );  % Index 3 corresponds to SNR = 30
cntl_specs = squeeze( line_result.out_oxsa_fits(lineI,noiseI, :,:) );
cntl_specs = fftshift(fft(cntl_specs,[],2),2);
taxis = line_result.taxis;
norm_factor = max(abs(noisy_specs), [], 'all');
noisy_specs = noisy_specs ./ norm_factor;
cntl_specs = cntl_specs ./ norm_factor;
for i=1:4
    nexttile;
    residual = abs(noisy_specs(idx(i),:)) - abs(cntl_specs(idx(i),:));
    plot( ppm_ax, abs(noisy_specs(idx(i),:)), 'k-', 'LineWidth',2, 'DisplayName','Sim. Data');
    hold on;
    plot( ppm_ax, abs(cntl_specs(idx(i),:)), 'r-', 'LineWidth',1, 'DisplayName','Spectral Fit' );
    plot( ppm_ax, residual, 'g-', 'LineWidth',0.75, 'DisplayName','Residual' );
    hold off;
    ax = gca;
    xlim([-2,10]);
    set(ax, 'XDir','reverse');
    ax.XTick = [];
    ax.YTick = [];
    ylim([-0.1,1.15]);
    time_note = sprintf('%d min', ceil(taxis(idx(i))));
    time_note = text(-1.75,1.075, time_note, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','right');
end
nexttile(1);
legend('FontSize',fontsize/1.5, 'Location','northwest', 'Position',[0.0150, 0.7527, 0.3737, 0.1806]);


% 
figure('Name','Noise Distributions', 'Position',[-920, 121, 692, 376]);
t = tiledlayout(1,2, 'TileSpacing','tight', 'Padding','tight');
fontsize = 16;
fit_labels = {'Spec-Kin Recon', 'OXSA Recon'};

nexttile;
tss = squeeze( abs( line_result.out_noise_specs(lineI,:, :,:) ) );
tss = sum( tss.^2, [2,3] );
constr30_resids = squeeze( abs( line_result.out_noise_specs(lineI,:, :,:) ) - abs( line_result.out_constr_fits(lineI,:, :,:) ) );
constr30_rss = sum( constr30_resids.^2, [2,3] );
oxsa_fits = fftshift(fft( line_result.out_oxsa_fits ,[],4 ), 4);
oxsa30_resids = squeeze( abs( line_result.out_noise_specs(lineI,:, :,:) ) - abs( oxsa_fits(lineI,:, :,:) ) );
oxsa30_rss = sum( oxsa30_resids.^2, [2,3] );
line30_resids = [constr30_rss./tss, oxsa30_rss./tss];
boxchart(line30_resids*100);
box on;
grid on; 
ax = gca;
ylim([1.4,2.6]);
ax.XTickLabels = fit_labels;
ylabel('Normalized RSS (%)', 'FontSize',fontsize);
ax.FontSize = fontsize/1.25;
ax.XTickLabelRotation = 20;
sub_title = sprintf('R_2* = %d', line_result.linewidths(lineI));
title(sub_title, 'FontSize',fontsize);

nexttile;
tss = squeeze( abs( line_result.out_noise_specs(lineI+2,:, :,:) ) );
tss = sum( tss.^2, [2,3] );
constr50_resids = squeeze( abs( line_result.out_noise_specs(lineI+2,:, :,:) ) - abs( line_result.out_constr_fits(lineI+2,:, :,:) ) );
constr50_rss = sum( constr50_resids.^2, [2,3] );
oxsa_fits = fftshift(fft( line_result.out_oxsa_fits ,[],4 ), 4);
oxsa50_resids = squeeze( abs( line_result.out_noise_specs(lineI+2,:, :,:) ) - abs( oxsa_fits(lineI+2,:, :,:) ) );
oxsa50_rss = sum( oxsa50_resids.^2, [2,3] );
line50_resids = [constr50_rss./tss, oxsa50_rss./tss];
boxchart(line50_resids*100);
box on; 
grid on;
ax = gca;
ylim([1.4,2.6]);
ax.XTickLabels = fit_labels;
ax.FontSize = fontsize/1.25;
ax.XTickLabelRotation = 20;
sub_title = sprintf('R_2* = %d', line_result.linewidths(lineI+2));
title(sub_title, 'FontSize',fontsize);





