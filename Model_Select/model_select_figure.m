close all;
clear; 
clc; 

%{
    Combine all the best parts of AIC and Skewing angle into a single
    figure and call it a day. 
%}

%% Calculate AICs
load('./Sim_Data_Output_2/simulation_data.mat');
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


%% Calculate model skewing angles
addpath('./constr_spec_model_a');
addpath('./constr_spec_model_b');
addpath('./constr_spec_model_c');
addpath('./constr_spec_model_d');
addpath('./constr_spec_model_e');

taxis = -3:0.5:60; % !! Fix me
model_funcs = {@model_a,@model_b,@model_c,@model_d,@model_e};
skewing_angles = zeros(length(model_funcs), 6);
for j = 1:length(model_funcs)
    
    model_func = model_funcs{j};
    this_p_key = popts_key(j, 1, 6:end); 

    for i = 1:6
        this_popt = popts(j, i, 6:end);
        k = nnz( this_popt );  % <-- number of non-zero parameters
        this_popt = squeeze( this_popt(:,:,1:k) );

        t_inj = 0.5;
        kinetic_model = @(x) model_func(x, taxis, t_inj);
        J = jacobianest( kinetic_model, this_popt );

        S = J;
        % disp( size(J) );
        num = det( S'*S);
        den = prod( sum(S.^2,1) );
        skewing_angle = (num/den) ^ (1 / (2*k-2));
        if den == 0
            fprintf('Havoc!\n');
            skewing_angles( j,i ) = 0;
        elseif imag(skewing_angle) > 0.0001   % Not sure why I should have to check for this
            fprintf('Imaginary havoc!\n');
            skewing_angles( j,i ) = real(skewing_angle);
        else
            skewing_angles( j,i ) = real(skewing_angle);
        end

    end

end


%% Plot results
figure('Name','Paper Figure 6', 'Position',[205, 332, 706, 420]);
t = tiledlayout(1,2, 'TileSpacing','tight', 'Padding','tight');
fontsize = 20;

% Skewing Angle Results
nexttile;
model_labels = {'A','B','C','D','E'};
boxchart(skewing_angles');
hold on; 
for g = 1:5
    jx = g + (rand(6,1) - 0.5) * 0.3;
    scatter(jx, skewing_angles(g,:), 'MarkerEdgeColor','k', 'LineWidth',1, 'MarkerFaceColor','k');
end
box on; 
grid on;
ylabel('Skewing Angle', 'FontSize',fontsize);
ax = gca; 
ax.XTickLabels = model_labels;
text(0.02,0.95, 'A', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');

% AIC Results
nexttile;
fontsize = 20;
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
    scatter(jx, plot_aics(g,:), 'MarkerEdgeColor','k', 'LineWidth',1, 'MarkerFaceColor','k');
end
box on;
grid on;
ylabel('\Delta AICc', 'FontSize',fontsize);
ax = gca; 
ax.XTickLabels = model_labels;
text(0.02,0.95, 'B', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
xlabel(t, 'Candidate Model', 'FontSize',fontsize);


%% Perform and ANOVA test to figure out if there are any significant differences
figure('Position',[928, 332, 560, 420]);
model_labels = {'A','B','C','D','E'};
[p_anova, anova_table, stats] = anova1(skewing_angles', model_labels,'off');
fprintf('\n=========================================\n');
fprintf('          ONE-WAY ANOVA RESULTS          \n');
fprintf('=========================================\n');
disp(anova_table);

% 2. Perform Post-Hoc Multiple Comparisons (Tukey's HSD)
% If the overall ANOVA is significant (p < 0.05), find out WHICH groups differ.
if p_anova < 0.05
    fprintf('\nThe ANOVA test is significant (p = %e).\n', p_anova);
    fprintf('Performing post-hoc pairwise comparisons...\n\n');
    
    % multcompare automatically opens an interactive figure displaying the 
    % comparison intervals for each group.
    [comparison_results, group_means, h_multfig, gnames] = multcompare(stats);
    
    % Convert the numeric results matrix into a clean, readable MATLAB table
    anova_posthoc_table = table(...
        gnames(comparison_results(:,1)), ...
        gnames(comparison_results(:,2)), ...
        comparison_results(:,3), ... % Lower limit of 95% CI
        comparison_results(:,4), ... % Estimated difference between means
        comparison_results(:,5), ... % Upper limit of 95% CI
        comparison_results(:,6), ... % P-value for this specific pair
        'VariableNames', {'Group_1', 'Group_2', 'Lower_Limit', 'Difference', 'Upper_Limit', 'P_Value'});
    
    fprintf('=========================================\n');
    fprintf('       PAIRWISE COMPARISON RESULTS       \n');
    fprintf('=========================================\n');
    disp(anova_posthoc_table);
    
else
    fprintf('\nThe ANOVA test is NOT significant (p = %.4f).\n', p_anova);
    fprintf('There is no statistically significant difference between any of the group means.\n');
end

