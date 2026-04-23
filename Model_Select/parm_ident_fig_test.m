
close all;
clear; 
clc;

%{
Nov. 14 2025

This will be figure 4 in draft 4

The point: Using an information theoretic approach, the simplest model
examined (modifed Tofts, model E) is the most parsimonious.
%}

% Custom diverging colormap
% map1 = [linspace(0,1,128)', linspace(0,1,128)', ones(128,1)]; % Blue to White
% map2 = [ones(128,1), linspace(1,0,128)', linspace(1,0,128)']; % White to Red
% custom_map = [map1; map2];


models = [1,2,3,4,5];
data_set = 4;
color_lim = [0,1];
load('ident_data_20260402.mat');

parm_labels = {...
    {'\mu', 'T_{max}^{BBB}', 'R_{aL}', 'V_{max}^{UP}', 'V_{max}^{glyc}', 'k_{TCA}', 'k_{Lac/Glx}', 'v_p', 'v_{en}', 'v_{ef}'},...
    {'\mu', 'T_{max}^{BBB}', 'V_{max}^{UP}', 'V_{max}^{glyc}', 'k_{TCA}','k_{Lac/Glx}', 'v_p',     'v_{ef}', '',    ''},...
    {'\mu', 'T_{max}^{BBB}', 'V_{max}^{UP}', 'k_{TCA}',      'k_{Lac/Glx}', 'v_p',    'v_{ef}',      '',     '',    ''},...
    {'\mu', 'T_{max}^{BBB}', 'V_{max}^{UP}', 'v_p',               '',         '',        '',         '',     '',    ''},...
    {'\mu', 'k_{ve}',        'k_{glyc}',     'v_p',               '',         '',        '',         '',     '',    ''}...
    }; 

fig5 = figure('Name','Paper Figure 5', 'Position',[68, 188, 1210, 744]);
tiledlayout(2,6, 'TileSpacing','tight', 'Padding','tight');
fontsize = 24;
tile_indeces = [1,3,5, 8,10];
for i=1:length(models)
    n_spec_parms = 7;
    k = sum( strlength(popt_keys( :, models(i), 1))>0 );
    % popt_labels = popt_keys(n_spec_parms:k, models(i), data_set);
    this_tile = tile_indeces(i);
    cur_ax = nexttile(this_tile, [1,2]);
    covar_img = cvses(n_spec_parms:k, n_spec_parms:k, models(i), :);
    disp(size(covar_img))
    covar_img = squeeze( mean(covar_img,4) );
    disp(size(covar_img))
    imagesc( covar_img );
    axis square; 
    % clim(color_lim);
    % colormap(custom_map);
    popt_labels = parm_labels{i}(1:k-n_spec_parms+1);
    set( cur_ax, 'XTick',1:k, 'XTickLabel',popt_labels );
    set( cur_ax, 'YTick',1:k, 'YTickLabel',popt_labels );
    set( cur_ax, 'FontSize',fontsize/2 );
    xtickangle(cur_ax, 90);
    % set(gca, 'ColorScale','log');
    ax = gca;
    cb = colorbar(ax, 'Location','EastOutside');
    cb.FontSize = fontsize / 1.75; 
end
nexttile(1);
title('Model A', 'FontSize',fontsize);
nexttile(3);
title('Model B', 'FontSize',fontsize); 
nexttile(5);
title('Model C', 'FontSize',fontsize);
nexttile(8);
title('Model D', 'FontSize',fontsize);
nexttile(10);
title('Model E', 'FontSize',fontsize);

nexttile(1);
ax = gca; 
ax.CLim = [0,999];

nexttile(8);
ax = gca;
ax.CLim = [0,0.002];

nexttile(10);
ax = gca;
ax.CLim = [0,0.20];
