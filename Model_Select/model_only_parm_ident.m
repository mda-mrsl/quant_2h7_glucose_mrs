clear; 
close all; 

addpath('../BrukerIO');
addpath('./constr_spec_model_a');
addpath('./constr_spec_model_b');
addpath('./constr_spec_model_c');
addpath('./constr_spec_model_d');
addpath('./constr_spec_model_e');

n_time_avgs = 150;
line_broad = 15;

%% Calculate practical identifiability of all models on all datasets
tic; 
data_dirs = {'InVivo_Control_1', 'InVivo_DAOY_1',...
             'InVivo_Control_2', 'InVivo_DAOY_2',...
             'InVivo_Control_3', 'InVivo_DAOY_3'};
load('./Sim_Data_Output_1/simulation_data.mat');

model_funcs = {@model_a,@model_b,@model_c,@model_d,@model_e};
popt_keys = strings(10, length(model_funcs), length(data_dirs));
cvses = zeros(10,10, length(model_funcs), length(data_dirs));
skewing_angles = zeros(length(model_funcs), length(data_dirs));
tic;
fprintf('Starting parameter identifiability calculations...\n'); 
for j = 1:length(model_funcs)
    
    model_func = model_funcs{j};

    figure_title = sprintf('Reconstruction_%d',j);
    full_fig = figure('Name',figure_title, 'Position',[414, 93, 434, 658]);
    ident_fig = tiledlayout(3,2, 'TileSpacing','tight', 'Padding','none');
    fontsize = 15;
    
    this_p_key = popts_key(j, 1, 6:end); 

    for i = 1:length(data_dirs)
    
        this_popt = popts(j, i, 6:end);
        k = nnz( this_popt );  % <-- number of non-zero parameters
        this_popt = squeeze( this_popt(:,:,1:k) );


        data_dir = fullfile('../Raw_Data/', data_dirs{i});

        % Find the noise level of the data set
        [specs, taxis, freq_ax] = ...
            time_avg_mrs('data_dir',data_dir,...
                         'n_time_avgs',n_time_avgs,...
                         'display',0,...
                         'lb',line_broad);
        noise_sample = specs(1,10:35);  % Sample near edges but not on edges to avoid alias artifact and peak tails
        rice_std = std(noise_sample,[],'all')^2;
        gauss_var = (rice_std^2) / (2-pi/2);  % This is the gaussian variance of the noise distribution

        t_inj = 0.5;

        meth = readBrukerHeader( fullfile(data_dir,'method') );
        tr = meth.PVM_RepetitionTime;  % in ms
        pulse1 = meth.ExcPulse1;
        pulse1 = strrep(pulse1, '(','');
        pulse1 = strrep(pulse1, ')','');
        pulse1 = strsplit(pulse1, ',');
        fa = str2double( pulse1{3} );  % in degrees
        acqp = [tr, fa];

        kinetic_model = @(x) model_func(x, taxis, t_inj);

        J = jacobianest( kinetic_model, this_popt );
        FIM = 1/(gauss_var) * (J'*J);

        covar = FIM^-1;
        cvs = covar ./ (this_popt*this_popt');
        cvs = sqrt( abs(cvs) );
        cvses(1:k,1:k, j,i) = cvs;
        
        % Calculate the skewing angle from "Two new methods to assess PK..."
        %   May or may not actually use this metric
        S = J;
        num = det( S'*S);
        den = prod( sum(S.^2,1) );
        skewing_angle = (num/den) ^ (1 / (2*k-2));
        skewing_angles( j,i ) = skewing_angle;

        cur_ax = nexttile(ident_fig);
        imagesc(cvs);
        axis square;
        color_lim = [0,1];
        clim(color_lim);
        set( cur_ax, 'XTick',1:length(this_p_key), 'XTickLabel',this_p_key );
        set( cur_ax, 'YTick',1:length(this_p_key), 'YTickLabel',this_p_key );
        xtickangle(cur_ax, 90);
        drawnow;

        elapsed = toc;
        fprintf('\t\tFinished dataset %d / %d      (%.0f min or %.2f hrs)\n', i, length(data_dirs), elapsed/60, elapsed/60/60);
    end
    nexttile(ident_fig,1);
    title('Healthy Models', 'FontSize',fontsize);
    nexttile(ident_fig,2);
    title('DAOY Models', 'FontSize',fontsize);
    ax = axes(full_fig, 'visible','off');
    ax.Title.Visible = 'off';
    ax.XLabel.Visible = 'off';
    ax.YLabel.Visible = 'off';
    cb = colorbar(ax);
    clim(color_lim);
    % save_file = sprintf('./%s/%s.fig', folder_name, figure_title);
    % savefig(full_fig, save_file);
    fprintf('\tFinished model %d / %d\n', j, length(model_funcs));

end
elapsed_time = toc; 
fprintf('Analysis complete. Total time %.2f min.\n', elapsed_time/60);
save('ident_data.mat', 'cvses','popt_keys', 'skewing_angles');


%% Plot the covariances a la paper figure
figure('Name','Covar Matrices', 'Position',[68, 188, 1210, 744]);
fontsize = 20;
models = [1,2,3,4,5];
mod_ks = [11,9,8,5,5];

parm_labels = {...
    {'Ampl', '\mu', 'T_{max}^{BBB}', 'R_{aL}', 'V_{max}^{UP}', 'V_{max}^{glyc}', 'k_{TCA}', 'k_{Lac/Glx}', 'v_p', 'v_{en}', 'v_{ef}'},...
    {'Ampl', '\mu', 'T_{max}^{BBB}', 'V_{max}^{UP}', 'V_{max}^{glyc}', 'k_{TCA}','k_{Lac/Glx}', 'v_p',     'v_{ef}', '',    ''},...
    {'Ampl', '\mu', 'T_{max}^{BBB}', 'V_{max}^{UP}', 'k_{TCA}',      'k_{Lac/Glx}', 'v_p',    'v_{ef}',      '',     '',    ''},...
    {'Ampl', '\mu', 'T_{max}^{BBB}', 'V_{max}^{UP}', 'v_p',               '',         '',        '',         '',     '',    ''},...
    {'Ampl', '\mu', 'k_{ve}',        'k_{glyc}',     'v_p',               '',         '',        '',         '',     '',    ''}...
    }; 

tiledlayout(2,6, 'TileSpacing','tight', 'Padding','tight');
fontsize = 24;
tile_indeces = [1,3,5, 8,10];
for i=1:5
    n_spec_parms = 1;
    % k = sum( strlength(popt_keys( :, models(i), 1))>0 );
    k = mod_ks(i);
    % popt_labels = popt_keys(n_spec_parms:k, models(i), data_set);
    this_tile = tile_indeces(i);
    cur_ax = nexttile(this_tile, [1,2]);
    covar_img = cvses(n_spec_parms:k, n_spec_parms:k, models(i), :);
    covar_img = squeeze( mean(covar_img,4) );
    imagesc( covar_img );
    axis square; 
    clim(color_lim);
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


%% Plot the skewing angles because what the hell
figure('Name','Skewing Angles', 'Position',[1312, 275, 471, 420]);
fontsize = 20;
% model_labels = {'','A','B','C','D','E',''};
model_labels = {'A','B','C','D','E'};
% plot_aics = zeros(5,6);
% for i=1:5
%     this_aic = squeeze( del_aics(:,:,i) );
%     plot_aics(i,:) = this_aic(:);
% end

boxchart(skewing_angles');
hold on; 
for g = 1:5
    jx = g + (rand(6,1) - 0.5) * 0.3;
    % scatter(jx, plot_aics(g,:), 20, 'filled', 'MarkerFaceAlpha',1);
    scatter(jx, skewing_angles(g,:), 'MarkerEdgeColor','k', 'LineWidth',1, 'MarkerFaceColor','k');
end
grid on;
ylabel('Skewing Angle', 'FontSize',fontsize);
ax = gca; 
ax.XTickLabels = model_labels;
xlabel('Candidate Model', 'FontSize',fontsize);


