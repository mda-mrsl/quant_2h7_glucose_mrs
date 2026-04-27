% close all;
% clc; 
clear;

addpath('../BrukerIO');
%{
    March 13, 2026

Combining two previous figures from Draft 3 to make new figure. This should
be figure 3 of Draft 4.

The point:
    We encounter a weird HDO spike in some of our reconstructions. It's
tempting to believe that there's some physiological response happening, but
it's actually an artifact from misattributing the sharp glucose rise to the
HDO peak. We can reproduce the effect in simulation. 
%}


%% Panel A: spectral fitting to demonstrate the artifact in vivo
na_conc = 12.24; % mM -- 15.3 * 0.8
n_time_avgs = 150; % About a minute of averaging
t1_hdo = 250;  % ms
t1_d7g = 60;   % ms
t_inj = [3,3.5];  % Start and end of glucose infusion in minutes
line_broad = 15; % Amount of line broadening to apply in Hz

figure('Name','Paper Figure 3', 'Position',[63, 416, 896, 563]);
t = tiledlayout(2,2, 'TileSpacing','tight', 'Padding','none');
fontsize = 15;

data_dirs = {'InVivo_Control_1', 'InVivo_DAOY_1',...
             'InVivo_Control_2', 'InVivo_DAOY_2',...
             'InVivo_Control_3', 'InVivo_DAOY_3'}; 

data_dir = fullfile('..\Raw_Data\InVivo_Control_2');
method = readBrukerHeader( fullfile(data_dir,'method') );
tr = method.PVM_RepetitionTime;
pulse1 = method.ExcPulse1;
pulse1 = strrep(pulse1, '(','');
pulse1 = strrep(pulse1, ')','');
pulse1 = strsplit(pulse1, ','); 
fa = str2double( pulse1{3} ); % degrees

[specs, taxis, ppm_ax] = time_avg_mrs('data_dir',data_dir,...
                                      'n_time_avgs',n_time_avgs,...
                                      'display',0,...
                                      'lb',line_broad);

% Spectral fitting
[n_specs,~] = size(specs);
n_fits = 1;
jbopts = optimset('display','off');
guess = [1.5,4.7,   1,0];
lb    = [0.1,4.5, .1,-.5];
ub    = [  5,4.9,   5,.5];
guess = [guess(:)', .5*ones(1,n_specs*2)];
lb    = [lb(:)',      zeros(1,n_specs*2)];
ub    = [ub(:)',    75*ones(1,n_specs*2)]; 
bestresid = Inf;
for j=1:n_fits
    p0 = guess*10 .* rand(size(guess));
    [fits, resid] = lsqnonlin(@(x) spec_obj(0,ppm_ax,taxis, x, abs(specs)),...
        p0, lb, ub, jbopts);
    if resid < bestresid
        bestresid = resid;
        bestfits = fits;
    end
end
popt = bestfits;
fit_specs = spec_obj(0,ppm_ax, taxis, popt);
hdos = popt(5:2:end);
d7gs = popt(6:2:end);

% Normalize to NA HDO and account for saturation effects
na_auc = mean( hdos(taxis<0) );
sf_d7g = (1-exp(-tr/t1_d7g)) / (1-exp(-tr/t1_d7g)*cosd(fa));
sf_hdo = (1-exp(-tr/t1_hdo)) / (1-exp(-tr/t1_hdo)*cosd(fa));
d7g_concs = d7gs./na_auc / sf_d7g * sf_hdo * na_conc / 7;
hdo_concs = hdos./na_auc * na_conc;
hdo_concs = hdo_concs - na_conc;

% Apply kinetic model constrained reconstruction to the example data
verbose = 1;
n_fits = 5;
l_inf = 0.5; % Duration of infusion
% Add reconstruction code call here

%% First plot the in vivo data with the problem
nexttile(t, 1);
plot(taxis, d7g_concs, 'go-', 'LineWidth',1.25, 'MarkerSize',3, 'DisplayName','[Glc.]');
hold on;
plot(taxis, hdo_concs, 'bo-', 'LineWidth',1.25, 'MarkerSize',3, 'DisplayName','[HDO]');
xlim([-3,60]);
ylim([min([d7g_concs,hdo_concs]-0.05,[],'all'), max([d7g_concs,hdo_concs],[],'all')*1.05]);
hold off;
grid on;
% ylabel('Concentration (mM)', 'FontSize',fontsize);
xlabel(t, 'Time since infusion (min)', 'FontSize',fontsize);
ylabel(t, 'Concentration (mM)', 'FontSize',fontsize);
% legend([dotted;solid], 'FontSize',fontsize/1.5, 'Location','north');
drawnow;
title('In Vivo: Spectral Recon Only', 'FontSize',fontsize);
xlim([-6, 60]);

[~,inj_time] = min( abs(taxis) ); 

% Add artifact annotation
annotation('arrow', [.065,.09],[.7,.615], 'Color','r', 'LineWidth',2);    % tile 3
text(0.01,.9, 'A', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
box on; 

% Love me a cheeky little demo plot
fig = figure('Name','In Vivo Spectra', 'Position',[715, 31, 560, 420]);
plot_spectra(fig, specs, ppm_ax, fit_specs);

%% Show the assumed kinetics in Panel B
% load('panelb_sim_20251106.mat');
% load('panelb_sim_20260419.mat');
load('panelb_sim.mat');

nexttile(t, 2);
plot(taxis, assumed_d7g, 'g-', 'LineWidth',2, 'DisplayName','[Glc.]');
hold on; 
plot(taxis, assumed_hdo, 'b-', 'LineWidth',2, 'DisplayName','[HDO]');

hold off;
xlim([-6, 60]);
ylim([min([d7g_concs,hdo_concs]-0.05,[],'all'), max([d7g_concs,hdo_concs],[],'all')*1.05]);
grid on;
legend('FontSize',fontsize/1.25, 'Location','North');
% ylabel('Concentration (mM)', 'FontSize',fontsize);
text(0.01,.9, 'B', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
title('Simulation Ground Truth', 'FontSize',fontsize);


%% Show the naive reconstruction in Panel C
nexttile(t,3);
plot(taxis, fit_d7g, 'g-', 'LineWidth',2, 'MarkerSize',3, 'DisplayName','Fit [Glc.]');
hold on;
plot(taxis, assumed_d7g, 'gx', 'MarkerSize',6, 'DisplayName','Assumed [Glc.]')
plot(taxis, fit_hdo, 'b-', 'LineWidth',2, 'MarkerSize',3, 'DisplayName','Fit [HDO]');
plot(taxis, assumed_hdo, 'bx', 'MarkerSize',6, 'DisplayName','Assumed [HDO]');
hold off;
xlim([-6, 60]);
grid on;
legend('FontSize', fontsize/1.5, 'Location','north'); 
ylim([min([d7g_concs,hdo_concs]-0.05,[],'all'), max([d7g_concs,hdo_concs],[],'all')*1.05]);
text(0.01,.9, 'C', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
title('Two-Lorentzian Simulation', 'FontSize',fontsize);
annotation('arrow', [.065,.087],[.19,.13], 'Color','r', 'LineWidth',2);    % tile 3


%% Show the constrained reconstruction in Panel D
nexttile(t,4);
plot(taxis, constr_curves(1,:), 'g-', 'LineWidth',2, 'DisplayName','Recon [Glc.]');
hold on; 
plot(taxis, assumed_d7g, 'gx', 'MarkerSize',6, 'DisplayName','Assumed [Glc.]')
plot(taxis, constr_curves(2,:), 'b-', 'LineWidth',2, 'DisplayName','Recon [HDO]');
plot(taxis, assumed_hdo, 'bx', 'MarkerSize',6, 'DisplayName','Assumed [HDO]');
hold off;
grid on;
legend('FontSize', fontsize/1.5, 'Location','north'); 
ylim([min([d7g_concs,hdo_concs]-0.05,[],'all'), max([d7g_concs,hdo_concs],[],'all')*1.05]);
text(0.01,.9, 'D', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
title('Model Constrained Recon Simulation', 'FontSize',fontsize);
xlim([-6, 60]);

