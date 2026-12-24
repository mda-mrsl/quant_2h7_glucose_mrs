close all;
clc; 
clear;

addpath('./constr_spec_dummy');
addpath('../BrukerIO');
%{
    May 15, 2026

Need to make the point obnoxiously clear. Going for a kind of flowcharty
type thing. 

The point:
    We encounter a weird HDO spike in some of our reconstructions. It's
tempting to believe that there's some physiological response happening, but
it's actually an artifact from misattributing the sharp glucose rise to the
HDO peak. We can reproduce the effect in simulation. 
%}

fontsize = 15;
% load('./artifact_sim_20260515.mat');
% load('./artifact_sim_20261112.mat');
load('./artifact_sim_20261112_best.mat');  % width = 50, SNR = 60


%% Step 1: Show the simulation ground truth
figure('Name','Ground Truth - Kinetics', 'Position',[287, 664, 489, 250]);
plot(taxis, assumed_kinetics(2,:), 'bx', 'LineWidth',1.25, 'DisplayName','\Delta[HDO]');
hold on;
plot(taxis, assumed_kinetics(1,:), 'gx', 'LineWidth',1, 'DisplayName','[Glc.]');
hold off;
grid on;
xlim([taxis(1),taxis(end)]);
ylim([-1,25]);
xlabel('Time (min)', 'FontSize',fontsize);
ylabel('Concentration (mM)', 'FontSize',fontsize);
legend('FontSize',fontsize/1.1, 'Location','northwest');

figure('Name','Grount Truth - Spectra', 'Position',[784, 668, 380, 310]);
t = tiledlayout(2,2, 'TileSpacing','tight', 'Padding','none');
norm_factor = max( abs(assumed_specs), [], 'all' );
assumed_specs = assumed_specs / norm_factor;
noisy_specs = noisy_specs / norm_factor;
ind_assumed_specs = ind_assumed_specs / norm_factor / 2.5;
idx = [1, 6, 50, length(taxis)];
for i=1:4
    nexttile;
    plot( ppm_ax, abs(assumed_specs(idx(i),:)), 'k-', 'LineWidth',2);
    hold on;
    plot( ppm_ax, squeeze(abs(ind_assumed_specs(2,idx(i),:))), 'b-', 'LineWidth',1 );
    plot( ppm_ax, squeeze(abs(ind_assumed_specs(1,idx(i),:))), 'g-', 'LineWidth',1 );
    hold off;
    ax = gca;
    xlim([-2,10]);
    set(ax, 'XDir','reverse');
    ax.XTick = [0, 2.5, 5, 7.5, 10];
    ax.TickDir = 'out';
    % ax.Box = 'off'; 
    ax.YTick = [];
    ylim([0,1.15]);
    time_note = sprintf('%d min', ceil(taxis(idx(i))));
    time_note = text(-1.75,1.075, time_note, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','right');
end


%% Step 2: The spectral, then kinetic approach sucks butt
figure('Name','Separate - Spectra', 'Position',[337, 308, 380, 310]);
t = tiledlayout(2,2, 'TileSpacing','tight', 'Padding','none');
cntl_specs = cntl_specs / norm_factor;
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
    ax.XTick = [0, 2.5, 5, 7.5, 10];
    ax.TickDir = 'out';
    ax.YTick = [];
    ylim([-0.05,1.15]);
    time_note = sprintf('%d min', ceil(taxis(idx(i))));
    time_note = text(-1.75,1.075, time_note, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','right');
end
nexttile(1);
legend('FontSize',fontsize/1.5, 'Location','northwest', 'Position',[0.0150, 0.7527, 0.3737, 0.1806]);


figure('Name','Separate - Kinetics', 'Position',[254, 34, 489, 250]);
ampl_fit = plot(taxis, cntl_kinetics(2,:), 'b.', 'LineWidth',1.5, 'DisplayName','Fitted Amplitudes');
hold on;
scatter(taxis, assumed_kinetics(1,:), 'gx', 'MarkerEdgeAlpha',0.5);
sim_data = scatter(taxis, assumed_kinetics(2,:), 'bx', 'MarkerEdgeAlpha',0.5, 'DisplayName','Sim Data');
plot(taxis, cntl_kinetics(1,:), 'g.', 'LineWidth',1.5);
plot(taxis, cntl_fits(1,:), 'g-', 'LineWidth',2);
kin_fit = plot(taxis, cntl_fits(2,:), 'b-', 'LineWidth',1.9, 'DisplayName','Kinetic Model Fit');
hold off;
grid on;
box on;
xlim([taxis(1),taxis(end)]);
ylim([-1,25]);
xlabel('Time (min)', 'FontSize',fontsize);
ylabel('Concentration (mM)', 'FontSize',fontsize);
legend([sim_data; ampl_fit; kin_fit], 'FontSize',fontsize/1.25, 'Location','northwest');


%% Step 3: The combined spectral-kinetic approach is the best you're going to get
figure('Name','Combined - Spectra', 'Position',[777, 307, 380, 310]);
t = tiledlayout(2,2, 'TileSpacing','tight', 'Padding','none');
constr_specs = constr_specs / norm_factor;
for i=1:4
    nexttile;
    residual = abs(noisy_specs(idx(i),:)) - abs(constr_specs(idx(i),:));
    plot( ppm_ax, abs(noisy_specs(idx(i),:)), 'k-', 'LineWidth',2, 'DisplayName','Sim Data');
    hold on;
    plot( ppm_ax, abs(constr_specs(idx(i),:)), 'r-', 'LineWidth',1, 'DisplayName','Constrained Fit' );
    plot( ppm_ax, residual, 'g-', 'LineWidth',0.75, 'DisplayName','Residual' );
    hold off;
    ax = gca;
    xlim([-2,10]);
    set(ax, 'XDir','reverse');
    ax.XTick = [0, 2.5, 5, 7.5, 10];
    ax.TickDir = 'out';
    ax.YTick = [];
    ylim([-0.05,1.15]);
    time_note = sprintf('%d min', ceil(taxis(idx(i))));
    time_note = text(-1.75,1.075, time_note, 'FontSize',fontsize/1.1, 'FontWeight','bold', 'HorizontalAlignment','right');
end
nexttile(1);
legend('FontSize',fontsize/1.5, 'Location','northwest', 'Position',[0.0150, 0.7527, 0.3737, 0.1806]);

figure('Name','Combined - Kinetics', 'Position',[755, 39, 489, 250]);
hold on;
scatter(taxis, assumed_kinetics(1,:), 'gx', 'MarkerEdgeAlpha',0.5);
% plot(taxis, assumed_kinetics(1,:), 'gx', 'LineWidth',0.25, 'MarkerSize',5);
sim_data = scatter(taxis, assumed_kinetics(2,:), 'bx', 'MarkerEdgeAlpha',0.5, 'DisplayName','Sim Data');
est_kin = plot(taxis, constr_fits(2,:), 'b-', 'LineWidth',2, 'DisplayName','Constrained Kinetics');
plot(taxis, constr_fits(1,:), 'g-', 'LineWidth',1.9);
hold off;
grid on;
box on;
xlim([taxis(1),taxis(end)]);
ylim([-1,25]);
xlabel('Time (min)', 'FontSize',fontsize);
ylabel('Concentration (mM)', 'FontSize',fontsize);
legend([sim_data; est_kin], 'FontSize',fontsize/1.25, 'Location','northwest');

