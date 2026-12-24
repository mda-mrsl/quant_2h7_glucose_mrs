close all;
clear;

addpath('../BrukerIO');
addpath('./constr_spec_model_e');
% addpath('./constr_spec_model_d');

%{
Created: Nov. 11 2025

This will be figure 6 in Draft 4.

The point: Integrating the full kinetic model as prior, we can completely
eliminate the artifacts. 
%}

n_time_avgs = 300; % About a minute of averaging
t1_hdo = 250;  % ms
t1_d7g = 35;   % ms
line_broad = 15; % Amount of line broadening to apply in Hz
verbose = 0;
n_fits = 1;  % 50
times_to_plot = [1,6,30,56];

tic;
fig7 = figure('Name','Paper Figure 7', 'Position',[535, 247, 1029, 666]);
parent = tiledlayout(2,2, 'TileSpacing','compact', 'Padding','tight', 'TileIndexing','rowmajor');
fontsize = 23;
text_offset = 0.3;

% Healthy animal summary
data_dir = fullfile('..\Raw_Data\InVivo_Control_3');
t_inj = 0.5;
[specs,fit_specs, conc_curves,taxis,ppm_ax, popt1,popt_key1] = ...
        constr_recon_mod_e(data_dir, n_time_avgs, line_broad, verbose, t_inj, n_fits);
fit_specs = abs(fit_specs);


%% Plot the spectral fits for an exemplar animal
bottom_left = tiledlayout(parent, 1,4, 'TileSpacing','tight', 'Padding','none');
for i=1:length(times_to_plot)
    nexttile(bottom_left);
    kinetics = times_to_plot(i);
    plot(ppm_ax,specs(kinetics,:), 'k-', 'LineWidth',2);
    hold on;
    plot(ppm_ax,fit_specs(kinetics,:), 'r-', 'LineWidth',1);
    hold off;
    ylim([0,1]);
    xlim([-2,10]);
    ax = gca;
    ax.XDir = 'reverse';
    ax.XTick = [];
    ax.YTick = [];
    ax.XTick = -1:2:9;
    time_annot = sprintf('%.1f min', taxis(kinetics));
    text(-1.7,0.9, time_annot,...
        'FontSize',fontsize/1.25, 'HorizontalAlignment','right');
    if i ==1
        text(0.02, 0.9, 'A', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
    end
end
xlabel(bottom_left, '\delta (^2H PPM)', 'FontSize',fontsize);
drawnow;
bottom_left.Layout.Tile = 1;
bottom_left.Layout.TileSpan = [1,2];


%% Plot the mean and standard devations over all the curves
load('../kinetic_parms.mat');
all_curves = reshape( all_curves, 2,5 ).';
data_dirs = reshape( data_dirs.', 2,5 ).';

kinetics = tiledlayout(parent, 1,2, 'TileSpacing','tight', 'Padding','tight');

healthy_stacked = cat(3, all_curves{:,1});
healthy_mean = squeeze( mean( healthy_stacked,3 ) );
healthy_var = squeeze( std( healthy_stacked,[],3 ) );
upper = healthy_mean + healthy_var;
lower = healthy_mean - healthy_var;
nexttile(kinetics,1);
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
text(0.02, 0.9, 'B', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');

tumor_stacked = cat(3, all_curves{:,2});
tumor_mean = squeeze( mean( tumor_stacked,3 ) );
tumor_var = squeeze( std( tumor_stacked,[],3 ) );
upper = tumor_mean + tumor_var;
lower = tumor_mean - tumor_var;
nexttile(kinetics,2);
hold on;
% D7G Plotting
glc = plot(taxis, tumor_mean(1,:), 'g-', 'LineWidth',2, 'DisplayName','  [Glc]');
fill( [taxis,fliplr(taxis)], [upper(1,:), fliplr(lower(1,:))], 'g', 'FaceAlpha',0.3, 'EdgeColor','none' );
% HDO Plotting
hdo = plot(taxis, tumor_mean(2,:), 'b-', 'LineWidth',2, 'DisplayName','{\Delta}[HDO]');
fill( [taxis,fliplr(taxis)], [upper(2,:), fliplr(lower(2,:))], 'b', 'FaceAlpha',0.3, 'EdgeColor','none' );
hold off; 
grid on;
box on;
xlim([taxis(1),taxis(end)]);
ylim([0,28]);
legend([glc;hdo], 'FontSize',fontsize, 'Location','northwest');
title('Tumor-bearing models', 'FontSize',fontsize);

xlabel(kinetics, 'Time Since Infusion (min)', 'Fontsize',fontsize);
ylabel(kinetics, 'Concentration (mM)', 'FontSize',fontsize);

kinetics.Layout.Tile = 3;
kinetics.Layout.TileSpan = [1,2];


