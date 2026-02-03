clear;

%{
    Figure 6 -- Nov. 14 2025

The point: Using an information theoretic approach, the simplest model
examined (modifed Tofts, model E) is the most parsimonious.
%}

load('./Sim_Data_Output_5/simulation_data.mat');
n = 60;
n_spec_parms = 5; % We only want to compare the kinetic model parameters
[n_mod, n_data_set] = size(rsses);
aics = zeros( size(rsses) ); 
for i = 1:n_mod
    k = sum( strlength(popts_key(i,1,:))>0 );
    k = k - n_spec_parms; 
    aics(i,:,:) = n*log( rsses(i,:,:) /n) + 2*k*n/(n-k-1);
end

aics = reshape(aics, 5,2,3);
del_aics = permute(aics, [2,3,1]);
del_aics(1,:,:) = del_aics(1,:,:) - repmat(min( del_aics(1,:,:), [], 3 ), 1,1,n_mod);
del_aics(2,:,:) = del_aics(2,:,:) - repmat(min( del_aics(2,:,:), [], 3 ), 1,1,n_mod); 

figure('Name','Paper Figure 6');
t = tiledlayout(1,2, 'TileSpacing','tight', 'Padding','tight');
fontsize = 20;
model_labels = {'','A','B','C','D','E',''};
for i=1:2
    nexttile;
    hold on;

    for j = 1:n_mod
        % plot(j, del_aics(i,1,j), 'k^', 'MarkerSize',8, 'LineWidth',1.1);
        % plot(j, del_aics(i,2,j), 'k^', 'MarkerSize',8, 'LineWidth',1.1);
        % plot(j, del_aics(i,3,j), 'k^', 'MarkerSize',8, 'LineWidth',1.1);

        plot(j, del_aics(i,1,j), 'k+', 'MarkerSize',8, 'LineWidth',1.1);
        plot(j, del_aics(i,2,j), 'ko', 'MarkerSize',8, 'LineWidth',1.1);
        plot(j, del_aics(i,3,j), 'kx', 'MarkerSize',8, 'LineWidth',1.1);
    end
    grid on;
    xlim([0,n_mod+1]);
    ylim([-2, 1.1*max(del_aics,[],'all')]);
    ax = gca; 
    ax.XTick = 0:1:n_mod+1;
    ax.XTickLabel = model_labels;
    ax.FontSize = fontsize/1.5;
end
nexttile(1); 
ylabel('\Delta AICc', 'FontSize',fontsize); 
title('Healthy Models', 'FontSize',fontsize);
nexttile(2);
ax = gca;
ax.YTickLabels = []; 
ax.XTickLabels = model_labels;
title('Tumor Models', 'FontSize',fontsize);

xlabel(t, 'Candidate Model', 'FontSize',fontsize);

mean_scores = squeeze( mean(del_aics,[1,2]) );
fprintf('Model A mean dAICc... %.2f\n', mean_scores(1));
fprintf('Model B mean dAICc... %.2f\n', mean_scores(2));
fprintf('Model C mean dAICc... %.2f\n', mean_scores(3));
fprintf('Model D mean dAICc... %.2f\n', mean_scores(4));
fprintf('Model E mean dAICc... %.2f\n\n', mean_scores(5));

fprintf('Healthy animal Model D mean... %.2f\n', squeeze(mean( del_aics(1,:,4) )));
fprintf('Tumor animal Model D mean... %.2f\n', squeeze(mean( del_aics(2,:,4) )));