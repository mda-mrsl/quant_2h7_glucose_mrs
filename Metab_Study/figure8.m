% close all;
clear;

% load('./kinetic_parms_20260109.mat');
% load('./kinetic_parms_20260203.mat');
load('./kinetic_parms_20260504.mat');
% load('./kinetic_parms.mat');

%{
    Figure 8 -- Nov. 13 2025

Read in data from constr_recon_summary.m to plot the optimized kinetic
parameters. 

The point: the kinetic model gives us quantitative metrics of tumor
glycolysis.
%}


figure('Name','Kinetic POPT Summary', 'Position',[10, 148, 281, 794]);
fontsize = 15;
tiledlayout(3,1, 'TileSpacing','tight', 'Padding','compact'); 
labels = {'', 'Healthy', 'Tumor', ''};

% kglyc
nexttile;
kgs = popts(:,4);
kgs = kgs * 60; % hr-1
kgs = reshape(kgs, 2,[]);
plot(ones(1,3), kgs(1,:), 'k^', 'MarkerSize',8);
hold on;
plot(2*ones(1,3), kgs(2,:), 'k^', 'MarkerSize',8);
xlim([0,3]);
y_sig = max(kgs, [], 'all') * 1.1;
plot([1,2],[y_sig,y_sig], 'r-', 'LineWidth',2);
[h,p] = ttest2(kgs(1,:),kgs(2,:));
if h
    p_val = sprintf('p = %.3f',p);
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.3f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('K_{glyc} (Hr^{-1})', 'FontSize',fontsize, 'FontWeight','bold');
% ylim([0.05,0.3]);
set(gca, 'XTickLabels', '');
grid on;

% kve
nexttile;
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
[h,p] = ttest2(kves(1,:),kves(2,:));
disp(p)
if h
    p_val = sprintf('p = %.3f',p);
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.3f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('K_{ve} (Hr^{-1})', 'FontSize',fontsize, 'FontWeight','bold');
% ylim([0.2,1.3]);
set(gca, 'XTickLabels', '');
grid on;

% vp
nexttile;
vps = popts(:,5);
vps = reshape(vps, 2,[]);
plot(ones(1,3), vps(1,:), 'k^', 'MarkerSize',8);
hold on;
plot(2*ones(1,3), vps(2,:), 'k^', 'MarkerSize',8);
xlim([0,3]);
y_sig = max(vps, [], 'all') * 1.1;
plot([1,2],[y_sig,y_sig], 'r-', 'LineWidth',2);
[h,p] = ttest2(vps(1,:),vps(2,:));
if h
    p_val = sprintf('p = %.3f',p);
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
else
    p_val = sprintf('p = %.3f',p);
    % text(1.5,y_sig*1.07, 'n.s.', 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
    text(1.5,y_sig*1.07, p_val, 'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','center');
end
ylabel('v_{p}', 'FontSize',fontsize, 'FontWeight','bold');
% ylim([0,0.1]);
grid on;
ax = gca;
ax.XTick = 0:4;
ax.XTickLabels = labels;
ax.XAxis.FontSize = fontsize;
ax.XAxis.FontWeight = 'bold';

