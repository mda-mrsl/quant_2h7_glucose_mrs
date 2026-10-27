close all;
clear;
clc;

%{
October 27, 2026

Script to analyze simulations from varying linewidth.

%}

load('./lineVaryResult_20261026_122806.mat');

% Plot a sample of the data to understand what this thing looks like
figure;
t = tiledlayout(5,2, 'TileSpacing','tight', 'Padding','tight');
fontsize = 15;

for lineI = 1:length(linewidths)
    constr_mean = squeeze( mean( squeeze(out_constr_concs(lineI,:,:,:)), 1 ) );
    constr_var = squeeze( std( squeeze(out_constr_concs(lineI,:,:,:)), [], 1 ) );
    oxsa_mean = squeeze( mean( squeeze(out_oxsa_concs(lineI,:,:,:)), 1 ) );
    oxsa_var = squeeze( std( squeeze(out_oxsa_concs(lineI,:,:,:)), [], 1 ) );
    
    nexttile; 
    hold on;
    sim_data = plot(taxis, kinetics(1,:), 'g-x', 'DisplayName','Assumed');
    plot(taxis, kinetics(2,:), 'b-x');
    % errorbar(taxis, constr_mean(1,:), constr_var(1,:), 'g--', 'LineWidth',1.9); 
    upper = constr_mean(1,:)+constr_var(1,:);
    lower = constr_mean(1,:)-constr_var(1,:);
    fill([taxis',fliplr(taxis')],[upper, fliplr(lower)], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
    upper = constr_mean(2,:)+constr_var(2,:);
    lower = constr_mean(2,:)-constr_var(2,:);
    fill([taxis',fliplr(taxis')],[upper, fliplr(lower)], 'b', 'FaceAlpha',0.3, 'EdgeColor','none' );
    hold off;
    grid on;
    xlim([taxis(1), taxis(end)]);
    ylim([0,30]);
    linewidth_label = sprintf('R_2* = %d', linewidths(lineI));
    ylabel( linewidth_label, 'FontSize',fontsize/1.5 );
    % legend([sim_data; constr_kin; oxsa_kin], 'FontSize',fontsize/1.25, 'Location','northwest');
    
    nexttile;
    hold on;
    sim_data = plot(taxis, kinetics(1,:), 'g-x', 'DisplayName','Assumed');
    plot(taxis, kinetics(2,:), 'b-x');
    upper = oxsa_mean(1,:)+oxsa_var(1,:);
    lower = oxsa_mean(1,:)-oxsa_var(1,:);
    fill([taxis',fliplr(taxis')],[upper, fliplr(lower)], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
    upper = oxsa_mean(2,:)+oxsa_var(2,:);
    lower = oxsa_mean(2,:)-oxsa_var(2,:);
    fill([taxis',fliplr(taxis')],[upper, fliplr(lower)], 'b', 'FaceAlpha',0.3, 'EdgeColor','none' );
    hold off;
    grid on;
    xlim([taxis(1), taxis(end)]);
    ylim([0,30]);
end
xlabel(t, 'Time Since Injection (min)', 'FontSize',fontsize);
ylabel(t, 'Concentration (mM)', 'FontSize',fontsize);
nexttile(1);
title('Spec-Kin Reconstruction', 'FontSize',fontsize);
nexttile(2);
title('OXSA Reconstruction', 'FontSize',fontsize);
