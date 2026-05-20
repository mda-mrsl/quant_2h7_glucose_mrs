close all;
clear;

addpath('./constr_spec_model_e');
% load('./kinetic_parms_20260109.mat');
% load('./kinetic_parms_20260203.mat');
% load('./kinetic_parms_20260504.mat');
load('./kinetic_parms_20260518.mat');
% load('./kinetic_parms.mat');

%{
    Figure 8 -- Nov. 13 2025

Read in data from constr_recon_summary.m to plot the optimized kinetic
parameters. 

The point: the kinetic model gives us quantitative metrics of tumor
glycolysis.
%}


%% Check to see if there are model-free metrics that can help us out
figure('Name','Kinetic Curves', 'Position',[305, 338, 602, 477]);
t = tiledlayout(3,2, 'TileSpacing','tight', 'Padding','tight');
fontsize = 15;
t_intersects = zeros(6,1);
for i=1:6
    nexttile; 
    model_curves = all_curves{i};
    plot( taxis, model_curves(1,:), 'g-', 'LineWidth',2 );
    hold on;
    plot( taxis, model_curves(2,:), 'b-', 'LineWidth',2 );
    hold off;
    grid on; 
    ylim([0, max(model_curves(1,:)*5)]);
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
figure('Name','Kinetic POPT Summary', 'Position',[10, 148, 281, 794]);
fontsize = 15;
tiledlayout(4,1, 'TileSpacing','tight', 'Padding','compact'); 
labels = {'', 'Healthy', 'Tumor', ''};

% kglyc
nexttile(2);
kgs = popts(:,4);
kgs = kgs * 60; % hr-1
kgs = reshape(kgs, 2,[]);
plot(ones(1,3), kgs(1,:), 'k^', 'MarkerSize',8);
hold on;
plot(2*ones(1,3), kgs(2,:), 'k^', 'MarkerSize',8);
xlim([0,3]);
ylim([1.5,5]);
y_sig = max(kgs, [], 'all') * 1.1;
plot([1,2],[y_sig,y_sig], 'r-', 'LineWidth',2);
% [h,p] = ttest2(kgs(1,:),kgs(2,:));
[p,h] = ranksum(kgs(1,:),kgs(2,:));
if h
    p_val = sprintf('p = %.1f',p);
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.1f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('K_{glyc} (Hr^{-1})', 'FontSize',fontsize, 'FontWeight','bold');
% ylim([0.05,0.3]);
set(gca, 'XTickLabels', '');
grid on;

% kve
nexttile(3);
kves = popts(:,3);
kves = kves * 60; % hr-1
kves = reshape(kves, 2,[]);
plot(ones(1,3), kves(1,:), 'k^', 'MarkerSize',8);
hold on;
plot(2*ones(1,3), kves(2,:), 'k^', 'MarkerSize',8);
xlim([0,3]);
y_sig = max(kves, [], 'all')*1.1;
plot([1,2],[y_sig,y_sig], 'r-', 'LineWidth',2);
% [h,p] = ttest2(kves(1,:),kves(2,:), 'Tail','Left');
[p,h] = ranksum(kves(1,:),kves(2,:));
if h
    p_val = sprintf('p = %.1f',p);
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.1f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('K_{ve} (Hr^{-1})', 'FontSize',fontsize, 'FontWeight','bold');
% ylim([0.2,1.3]);
set(gca, 'XTickLabels', '');
grid on;

% vp
nexttile(4);
vps = popts(:,5);
vps = reshape(vps, 2,[]);
plot(ones(1,3), vps(1,:), 'k^', 'MarkerSize',8);
hold on;
plot(2*ones(1,3), vps(2,:), 'k^', 'MarkerSize',8);
xlim([0,3]);
y_sig = max(vps, [], 'all') * 1.1;
plot([1,2],[y_sig,y_sig], 'r-', 'LineWidth',2);
% [h,p] = ttest2(vps(1,:),vps(2,:));
[p,h] = ranksum(vps(1,:),vps(2,:));
if h
    p_val = sprintf('p = %.1f',p);
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.1f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('v_{p}', 'FontSize',fontsize, 'FontWeight','bold');
ylim([0.3,0.8]);
grid on;
ax = gca;
ax.XTick = 0:4;
ax.XTickLabels = labels;
ax.XAxis.FontSize = fontsize;
ax.XAxis.FontWeight = 'bold';


%% Print some data for a prospective study with 80% power
kglyc_means = mean(kgs, 2);
kve_means = mean(kves, 2);
vp_means = mean(vps, 2); 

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
nexttile(1);
plot(ones(1,3), t_intersects(1,:), 'k^', 'MarkerSize',8);
hold on;
plot(2*ones(1,3), t_intersects(2,:), 'k^', 'MarkerSize',8);
xlim([0,3]);
ylim([5,35]);
y_sig = max(t_intersects, [], 'all') * 1.1;
plot([1,2],[y_sig,y_sig], 'r-', 'LineWidth',2);
% [h,p] = ttest2(t_intersects(1,:),t_intersects(2,:));
[p,h] = ranksum(t_intersects(1,:),t_intersects(2,:));
if h
    p_val = sprintf('p = %.1f',p);
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.1f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('Crossing Time (min)', 'FontSize',fontsize, 'FontWeight','bold');
% ylim([0.05,0.3]);
set(gca, 'XTickLabels', '');
grid on;
