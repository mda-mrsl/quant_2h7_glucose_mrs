close all;
clear;
clc;

%{
October 27, 2026

Script to analyze simulations from varying linewidth.

%}

line_result = load('./lineVaryResult_20261026_122806.mat');
noise_result = load('./noiseVaryResult_20261027_120314.mat');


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
    sim_data = plot(line_result.taxis, line_result.kinetics(1,:), 'gx', 'DisplayName','Assumed');
    plot(line_result.taxis, line_result.kinetics(2,:), 'bx');
    % errorbar(taxis, constr_mean(1,:), constr_var(1,:), 'g--', 'LineWidth',1.9); 
    upper = constr_mean(1,:)+constr_var(1,:);
    lower = constr_mean(1,:)-constr_var(1,:);
    fill([line_result.taxis',fliplr(line_result.taxis')],[upper, fliplr(lower)], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
    upper = constr_mean(2,:)+constr_var(2,:);
    lower = constr_mean(2,:)-constr_var(2,:);
    fill([line_result.taxis',fliplr(line_result.taxis')],[upper, fliplr(lower)], 'b', 'FaceAlpha',0.3, 'EdgeColor','none' );
    hold off;
    grid on;
    xlim([line_result.taxis(1), line_result.taxis(end)]);
    ylim([0,30]);
    linewidth_label = sprintf('R_2* = %d', line_result.linewidths(lineI));
    ylabel( linewidth_label, 'FontSize',fontsize/1.5 );
    % legend([sim_data; constr_kin; oxsa_kin], 'FontSize',fontsize/1.25, 'Location','northwest');
    
    nexttile;
    hold on;
    sim_data = plot(line_result.taxis, line_result.kinetics(1,:), 'gx', 'DisplayName','Assumed');
    plot(line_result.taxis, line_result.kinetics(2,:), 'bx');
    upper = oxsa_mean(1,:)+oxsa_var(1,:);
    lower = oxsa_mean(1,:)-oxsa_var(1,:);
    fill([line_result.taxis',fliplr(line_result.taxis')],[upper, fliplr(lower)], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
    upper = oxsa_mean(2,:)+oxsa_var(2,:);
    lower = oxsa_mean(2,:)-oxsa_var(2,:);
    fill([line_result.taxis',fliplr(line_result.taxis')],[upper, fliplr(lower)], 'b', 'FaceAlpha',0.3, 'EdgeColor','none' );
    hold off;
    grid on;
    xlim([line_result.taxis(1), line_result.taxis(end)]);
    ylim([0,30]);
end
xlabel(t, 'Time Since Injection (min)', 'FontSize',fontsize);
ylabel(t, 'Concentration (mM)', 'FontSize',fontsize);
nexttile(1);
title('Spec-Kin Reconstruction', 'FontSize',fontsize);
nexttile(2);
title('OXSA Reconstruction', 'FontSize',fontsize);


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
    % legend([sim_data; constr_kin; oxsa_kin], 'FontSize',fontsize/1.25, 'Location','northwest');
    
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