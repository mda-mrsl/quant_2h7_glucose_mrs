clear;
clc; 

%{
    Figure 6 -- Apr. 21 2026

The point: Using an information theoretic approach, the simplest model
examined (modifed Tofts, model E) is the most parsimonious.
%}

%% AIC plot
load('./Sim_Data_Output_1/simulation_data.mat');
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


figure('Name','Paper Figure 6', 'Position',[488, 242, 470.6, 420]);
fontsize = 20;
% model_labels = {'','A','B','C','D','E',''};
model_labels = {'A','B','C','D','E'};
plot_aics = zeros(5,6);
for i=1:5
    this_aic = squeeze( del_aics(:,:,i) );
    plot_aics(i,:) = this_aic(:);
end

boxchart(plot_aics');
hold on; 
for g = 1:5
    jx = g + (rand(6,1) - 0.5) * 0.3;
    % scatter(jx, plot_aics(g,:), 20, 'filled', 'MarkerFaceAlpha',1);
    scatter(jx, plot_aics(g,:), 'MarkerEdgeColor','k', 'LineWidth',1, 'MarkerFaceColor','k');
end
grid on;
ylabel('\Delta AICc', 'FontSize',fontsize);
ax = gca; 
ax.XTickLabels = model_labels;
xlabel('Candidate Model', 'FontSize',fontsize);


%% RSS Plot
figure('Name','Paper Figure 6', 'Position',[971, 243, 471, 420]);
fontsize = 20;
% model_labels = {'','A','B','C','D','E',''};
model_labels = {'A','B','C','D','E'};

boxchart(rsses');
hold on; 
for g = 1:5
    jx = g + (rand(6,1) - 0.5) * 0.3;
    scatter(jx, rsses(g,:), 'MarkerEdgeColor','k', 'LineWidth',1, 'MarkerFaceColor','k');
end
grid on;
ylabel('RSS', 'FontSize',fontsize);
ax = gca; 
ax.XTickLabels = model_labels;



mean_scores = squeeze( mean(del_aics,[1,2]) );
fprintf('Model A mean dAICc... %.2f\n', mean_scores(1));
fprintf('Model B mean dAICc... %.2f\n', mean_scores(2));
fprintf('Model C mean dAICc... %.2f\n', mean_scores(3));
fprintf('Model D mean dAICc... %.2f\n', mean_scores(4));
fprintf('Model E mean dAICc... %.2f\n\n', mean_scores(5));

fprintf('Healthy animal Model D mean... %.2f\n', squeeze(mean( del_aics(1,:,4) )));
fprintf('Tumor animal Model D mean... %.2f\n', squeeze(mean( del_aics(2,:,4) )));