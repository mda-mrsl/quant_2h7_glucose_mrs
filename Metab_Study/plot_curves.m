close all;
clear;
clc; 

load('kinetic_parms.mat');
all_curves = reshape( all_curves, 2,5 ).';
data_dirs = reshape( data_dirs.', 2,5 ).';



figure('Position',[397, 492, 890, 277]);
t = tiledlayout(1,2, 'TileSpacing','tight', 'Padding','tight');
fontsize = 15;

healthy_stacked = cat(3, all_curves{:,1});
healthy_mean = squeeze( mean( healthy_stacked,3 ) );
healthy_var = squeeze( std( healthy_stacked,[],3 ) );
upper = healthy_mean + healthy_var;
lower = healthy_mean - healthy_var;
nexttile;
hold on;
% D7G Plotting
glc = plot(taxis, healthy_mean(1,:), 'g-', 'LineWidth',2, 'DisplayName','  [Glc]');
fill( [taxis,fliplr(taxis)], [upper(1,:), fliplr(lower(1,:))], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
% HDO Plotting
hdo = plot(taxis, healthy_mean(2,:), 'b-', 'LineWidth',2, 'DisplayName','{\Delta}[HDO]');
fill( [taxis,fliplr(taxis)], [upper(2,:), fliplr(lower(2,:))], 'b', 'FaceAlpha',0.3, 'EdgeColor','none' );
hold off; 
grid on;
box on;
xlim([taxis(1),taxis(end)]);
ylim([0,28]);
title('Healthy models', 'FontSize',fontsize);
legend([glc;hdo], 'FontSize',fontsize, 'Location','northwest');

tumor_stacked = cat(3, all_curves{:,2});
tumor_mean = squeeze( mean( tumor_stacked,3 ) );
tumor_var = squeeze( std( tumor_stacked,[],3 ) );
upper = tumor_mean + tumor_var;
lower = tumor_mean - tumor_var;
nexttile;
hold on;
% D7G Plotting
plot(taxis, tumor_mean(1,:), 'g-', 'LineWidth',2);
fill( [taxis,fliplr(taxis)], [upper(1,:), fliplr(lower(1,:))], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
% HDO Plotting
plot(taxis, tumor_mean(2,:), 'b-', 'LineWidth',2);
fill( [taxis,fliplr(taxis)], [upper(2,:), fliplr(lower(2,:))], 'b', 'FaceAlpha',0.3, 'EdgeColor','none' );
hold off; 
grid on;
box on;
xlim([taxis(1),taxis(end)]);
ylim([0,28]);
title('Tumor-bearing models', 'FontSize',fontsize);

xlabel(t, 'Time Since Infusion (min)', 'Fontsize',fontsize);
ylabel(t, 'Concentration (mM)', 'FontSize',fontsize);