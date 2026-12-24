% close all;
clear;

addpath('./constr_spec_model_e');
% load('./kinetic_parms_20260109.mat');
% load('./kinetic_parms_20260203.mat');
% load('./kinetic_parms_20260504.mat');
% load('./kinetic_parms_20260518.mat');
% load('./kinetic_parms_20260810.mat');
% load('./kinetic_parms_20260811.mat');
% load('./kinetic_parms_20260813.mat');
% load('./kinetic_parms1000.mat');
load('./kinetic_parms.mat');

%{
    Figure 8 -- Nov. 13 2025

Read in data from constr_recon_summary.m to plot the optimized kinetic
parameters. 

The point: the kinetic model gives us quantitative metrics of tumor
glycolysis.
%}



%% Plot fitted time curves
figure('Name','Kinetic Curves', 'Position',[305, 338, 602, 477]);
t = tiledlayout(5,2, 'TileSpacing','tight', 'Padding','tight');
fontsize = 15;
t_intersects = zeros(10,1);
for i=1:10
    nexttile; 
    model_curves = all_curves{i};
    plot( taxis, model_curves(1,:), 'g-', 'LineWidth',2 );
    hold on;
    plot( taxis, model_curves(2,:), 'b-', 'LineWidth',2 );
    hold off;
    grid on; 
    % ylim([0, max(model_curves(1,:)*5)]);
    % ylim([0,27]);
    xlim([-5,63]);

    diff = model_curves(1,:) - model_curves(2,:);
    sign_change = find( diff(1:end-1) .* diff(2:end) < 0 );    
    t_int2 = taxis(sign_change+1);
    t_int1 = taxis(sign_change);
    t_intersect = t_int1 - (t_int2-t_int1)*(diff(sign_change) / (diff(sign_change+1)-diff(sign_change)) );
    t_intersects(i) = t_intersect;
end
nexttile(1);
title('Healthy Models', 'FontSize',fontsize);
nexttile(2);
title('DAOY Models', 'FontSize',fontsize);
ylabel(t, 'Concentration (mM)', 'FontSize',fontsize);
xlabel(t, 'Time (min)', 'FontSize',fontsize);


%% Check kinetic parameters and model free metric for significant difference
daoys = [2,4,6,8,10];             % Indices of directories containing data --> 8 seems to be outlier
cntls = [1,3,5,7,9];               

figure('Name','Kinetic POPT Summary', 'Position',[10, 148, 281, 794]);
fontsize = 15;
tiledlayout(4,1, 'TileSpacing','tight', 'Padding','compact'); 
labels = {'', 'Healthy', 'Tumor', ''};

% kglyc
nexttile(2);
kgs = popts(:,4);
kgs = kgs * 60; % hr-1
daoy_kgs = kgs( daoys );
cntl_kgs = kgs( cntls );
plot(ones(1,length(cntls)), cntl_kgs, 'k^', 'MarkerSize',8);
hold on;
plot(2*ones(1,length(daoys)), daoy_kgs, 'k^', 'MarkerSize',8);
xlim([0,3]);
ylim([0.0,6]);
y_sig = max(daoy_kgs, [], 'all') * 1.15;
plot([1,2],[y_sig,y_sig], 'r-', 'LineWidth',2);
[h,p] = ttest2(cntl_kgs,daoy_kgs, 'Tail','left');
% [p,h] = ranksum(cntl_kgs,daoy_kgs);
if h
    p_val = sprintf('p = %.3f',p);
    text(1.5,y_sig*1.1, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.3f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.1, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('K_{glyc} (Hr^{-1})', 'FontSize',fontsize, 'FontWeight','bold');
% ylim([0.05,0.3]);
set(gca, 'XTickLabels', '');
grid on;

% kve
nexttile(3);
kves = popts(:,3);
kves = kves * 60; % hr-1
daoy_kves = kves( daoys );
cntl_kves = kves( cntls );
plot(ones(1,length(cntls)), cntl_kves, 'k^', 'MarkerSize',8);
hold on;
plot(2*ones(1,length(daoys)), daoy_kves, 'k^', 'MarkerSize',8);
xlim([0,3]);
y_sig = max(daoy_kves, [], 'all')*1.15;
plot([1,2],[y_sig,y_sig], 'r-', 'LineWidth',2);
[h,p] = ttest2(cntl_kves,daoy_kves, 'Tail','left');
% [p,h] = ranksum(cntl_kves,daoy_kves);
if h
    p_val = sprintf('p = %.3f',p);
    text(1.5,y_sig*1.15, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.3f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.15, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('K_{ve} (Hr^{-1})', 'FontSize',fontsize, 'FontWeight','bold');
% ylim([0.5,15]);
ylim([0.025, 0.225]);
set(gca, 'XTickLabels', '');
grid on;

% vp
nexttile(4);
vps = popts(:,5);
daoy_vps = vps(daoys);
cntl_vps = vps(cntls);
plot(ones(1,length(cntls)), cntl_vps, 'k^', 'MarkerSize',8);
hold on;
plot(2*ones(1,length(daoys)), daoy_vps, 'k^', 'MarkerSize',8);
xlim([0,3]);
y_sig = max(cntl_vps, [], 'all') * 1.15;
plot([1,2],[y_sig,y_sig], 'r-', 'LineWidth',2);
[h,p] = ttest2(cntl_vps,daoy_vps);
% [p,h] = ranksum(cntl_vps,daoy_vps);
if h
    p_val = sprintf('p = %.3f',p);
    text(1.5,y_sig*1.15, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.3f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.15, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('v_{p}', 'FontSize',fontsize, 'FontWeight','bold');
ylim([-0.005,0.045]);
grid on;
ax = gca;
ax.XTick = 0:4;
ax.XTickLabels = labels;
ax.XAxis.FontSize = fontsize;
ax.XAxis.FontWeight = 'bold';


%% Print some data for a prospective study with 80% power
kglyc_means = mean(reshape(kgs,2,5)', 1);
kve_means = mean(reshape(kves,2,5)', 1);
vp_means = mean(reshape(vps,2,5)', 1); 

% Source: Sample size, power and effect size revisited: simplified and
% practical approaches in pre-clinical, clinical and laboratory studies
% Serdar et al., Biochem Med; 2020
d = kglyc_means(2) - kglyc_means(1);
r = 1;
sigma = std(kgs, [], 'all');
n_animals = (r+1) * (1.96+0.84)^2 * sigma^2 / ( r*d^2 );

fprintf('Parameter Means --- Healthy || Tumor\n');
fprintf('Kglyc:              %.2f        %.2f\n', kglyc_means(1), kglyc_means(2));
fprintf('Kve:                %.2f        %.2f\n', kve_means(1), kve_means(2));
fprintf('Vp:                 %.2e    %.2e\n', vp_means(1), vp_means(2));
fprintf('\n');
fprintf('Samples needed for 80%% power on Kglc difference: %d\n', ceil(n_animals));


% Plot the t_intersect
% figure('Name','Model-Free Metrics', 'Position',[912, 358, 386, 420]);
t_intersects = reshape(t_intersects, 2,[]);
cntl_tx = t_intersects(cntls);
daoy_tx = t_intersects(daoys);
nexttile(1);
plot(ones(1,length(cntls)), cntl_tx, 'k^', 'MarkerSize',8);
hold on;
plot(2*ones(1,length(daoys)), daoy_tx, 'k^', 'MarkerSize',8);
xlim([0,3]);
ylim([10,60]);
y_sig = max(cntl_tx, [], 'all') * 1.07;
plot([1,2],[y_sig,y_sig], 'r-', 'LineWidth',2);
[h,p] = ttest2(cntl_tx,daoy_tx, 'Tail','right');
% [p,h] = ranksum(cntl_tx,daoy_tx);
if h
    p_val = sprintf('p = %.3f',p);
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.3f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('Crossing Time (min)', 'FontSize',fontsize, 'FontWeight','bold');
set(gca, 'XTickLabels', '');
grid on;

tcross_means = mean(t_intersects, 2);
fprintf('t_cross:            %.2f        %.2f\n', tcross_means(1), tcross_means(2));


