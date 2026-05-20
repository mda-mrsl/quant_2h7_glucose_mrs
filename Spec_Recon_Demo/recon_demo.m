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
n_fits = 50;
times_to_plot = [1,6,30,56];

tic;
fig7 = figure('Name','Paper Figure 7', 'Position',[42, 136, 1578, 726]);
parent = tiledlayout(2,3, 'TileSpacing','compact', 'Padding','tight', 'TileIndexing','rowmajor');
fontsize = 23;
text_offset = 0.3;



kinetics = tiledlayout(parent, 2,1, 'TileSpacing','tight', 'Padding','tight');
% Healthy animal summary
nexttile(kinetics,1);
data_dir = fullfile('..\Raw_Data\InVivo_Control_3');
t_inj = 0.5;
[specs,fit_specs, conc_curves,taxis,ppm_ax, popt1,popt_key1] = ...
        constr_recon_mod_e(data_dir, n_time_avgs, line_broad, verbose, t_inj, n_fits);
% [specs,fit_specs, conc_curves,taxis,ppm_ax, popt1,popt_key1] = ...
%         constr_recon_mod_d(data_dir, n_time_avgs, line_broad, verbose, t_inj, n_fits);
fit_specs = abs(fit_specs);
plot(taxis, conc_curves(1,:), 'g-', 'LineWidth',2, 'DisplayName','[Glc.]');
hold on;
plot(taxis, conc_curves(2,:), 'b-', 'LineWidth',2, 'DisplayName','[HDO]');
hold off;
grid on;
xlim([-3,60]);
ylim([0,25]);
% xlabel('Time (min)', 'FontSize',fontsize);
ylabel(kinetics, 'Concentration (mM)', 'FontSize',fontsize);
legend('FontSize',fontsize/1.25, 'Location','NorthEast');
text(0.02, 0.9, 'A', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
kinetics.Layout.Tile = 1;
kinetics.Layout.TileSpan = [2,1];




bottom_left = tiledlayout(parent, 1,4, 'TileSpacing','tight', 'Padding','none');
for i=1:length(times_to_plot)
    nexttile(bottom_left);
    t = times_to_plot(i);
    plot(ppm_ax,specs(t,:), 'k-', 'LineWidth',2);
    hold on;
    plot(ppm_ax,fit_specs(t,:), 'r-', 'LineWidth',1);
    hold off;
    ylim([0,1]);
    xlim([-2,10]);
    ax = gca;
    ax.XDir = 'reverse';
    ax.XTick = [];
    ax.YTick = [];
    ax.XTick = -1:2:9;
    time_annot = sprintf('%.1f min', taxis(t));
    text(-1.7,0.9, time_annot,...
        'FontSize',fontsize/1.25, 'HorizontalAlignment','right');
    if i ==1
        text(0.02, 0.9, 'B', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
        ylabel('Healthy', 'FontSize',fontsize, 'FontWeight','bold');
    end
end
% xlabel(bottom_left, '\delta (^2H PPM)', 'FontSize',fontsize);
drawnow;
bottom_left.Layout.Tile = 2;
bottom_left.Layout.TileSpan = [1,2];

% DAOY animal summary
nexttile(kinetics,2);
% data_dir = fullfile('..\Raw_Data\InVivo_DAOY_3');
data_dir = fullfile('..\Raw_Data\InVivo_DAOY_2');
method = readBrukerHeader( fullfile(data_dir,'method') );
t_inj = 0.5;
[specs,fit_specs, conc_curves,taxis,ppm_ax, popt2,popt_key2] = ...
        constr_recon_mod_e(data_dir, n_time_avgs, line_broad, verbose, t_inj, n_fits);
% [specs,fit_specs, conc_curves,taxis,ppm_ax, popt2,popt_key2] = ...
%         constr_recon_mod_d(data_dir, n_time_avgs, line_broad, verbose, t_inj, n_fits);
fit_specs = abs(fit_specs);
plot(taxis, conc_curves(1,:), 'g-', 'LineWidth',2, 'DisplayName','[Glc.]');
hold on;
plot(taxis, conc_curves(2,:), 'b-', 'LineWidth',2, 'DisplayName','[HDO]');
hold off;
grid on;
xlim([-3,60]);
ylim([0,25]);
xlabel('Time (min)', 'FontSize',fontsize);
% ylabel('Conc. (mM)', 'FontSize',fontsize);

bottom_right = tiledlayout(parent, 1,4, 'TileSpacing','tight', 'Padding','none');
for i=1:length(times_to_plot)
    nexttile(bottom_right);
    t = times_to_plot(i);
    plot(ppm_ax,specs(t,:), 'k-', 'LineWidth',2);
    hold on;
    plot(ppm_ax,fit_specs(t,:), 'r-', 'LineWidth',1);
    hold off;
    ylim([0,1]);
    xlim([-2,10]);
    ax = gca;
    ax.XDir = 'reverse';
    ax.XTick = [];
    ax.YTick = [];
    ax.XTick = -1:2:9;
    time_annot = sprintf('%.1f min', taxis(t));
    text(-1.7,0.9, time_annot,...
        'FontSize',fontsize/1.25, 'HorizontalAlignment','right');
    if i ==1
        % text(0.02, 0.9, 'B', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
        ylabel('Tumor', 'FontSize',fontsize, 'FontWeight','bold');
    end
end
xlabel(bottom_right, '\delta (^2H PPM)', 'FontSize',fontsize);
drawnow;
bottom_right.Layout.Tile = 5;
bottom_right.Layout.TileSpan = [1,2];

% annotation('line', [0.035,0.985],[0.5,0.5], 'Color','k', 'LineWidth',1.5);
elapsed_time = toc; 
fprintf('Total figure-makin time: %.2f min\n', elapsed_time/60);




%% Test for Dr. Bankson -- What does the VIF look like?
if verbose
    figure('Name','VIF Check', 'Position',[42, 139, 560, 725]);
    tiledlayout(2,1, 'TileSpacing','tight', 'Padding','tight');
    
    nexttile;
    theta = popt1(6:end);
    [total_curves,ind_curves] = model_e(theta, taxis, t_inj);
    plot(taxis, total_curves(1,:), 'g-', 'LineWidth',2, 'DisplayName','[Glc]');
    hold on;
    plot(taxis, ind_curves(1,:), 'g:', 'LineWidth',2, 'DisplayName','[Glc_{iv}]');
    plot(taxis, ind_curves(2,:), 'g--', 'LineWidth',1, 'DisplayName','[Glc_{ev}]');
    plot(taxis, total_curves(2,:), 'b-', 'LineWidth',2, 'DisplayName','[HDO]');
    hold off;
    grid on; 
    xlim([-3,60]);
    xlabel('Time (min)', 'FontSize',fontsize, 'FontWeight','bold');
    ylabel('Conc. (mM)', 'FontSize',fontsize, 'FontWeight','bold');
    
    nexttile;
    theta = popt2(6:end);
    [total_curves,ind_curves] = model_e(theta, taxis, t_inj);
    plot(taxis, total_curves(1,:), 'g-', 'LineWidth',2, 'DisplayName','[Glc]');
    hold on;
    plot(taxis, ind_curves(1,:), 'g:', 'LineWidth',2, 'DisplayName','[Glc_{iv}]');
    plot(taxis, ind_curves(2,:), 'g--', 'LineWidth',1, 'DisplayName','[Glc_{ev}]');
    plot(taxis, total_curves(2,:), 'b-', 'LineWidth',2, 'DisplayName','[HDO]');
    hold off;
    grid on;
    xlim([-3,60]);
    xlabel('Time (min)', 'FontSize',fontsize, 'FontWeight','bold');
    ylabel('Conc. (mM)', 'FontSize',fontsize, 'FontWeight','bold');
    legend('FontSize',fontsize/1.5, 'Location','NorthWest');
end


