close all;
clear; 
clc; 

%{
    Combine all the best parts of AIC and Skewing angle into a single
    figure and call it a day. 
%}

%% Calculate AICs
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
        num = det( S'*S);
        den = prod( sum(S.^2,1) );
        skewing_angle = (num/den) ^ (1 / (2*k-2));
        skewing_angles( j,i ) = skewing_angle;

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
model_labels = {'B','C','D','E'};
plot_aics = zeros(4,6);
for i=2:5
    this_aic = squeeze( del_aics(:,:,i) );
    plot_aics(i-1,:) = this_aic(:);
end

boxchart(plot_aics');
hold on; 
for g = 1:4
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

