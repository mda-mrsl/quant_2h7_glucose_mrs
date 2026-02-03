clear;

addpath('../BrukerIO');
addpath('./constr_spec_model_a');
addpath('./constr_spec_model_b');
addpath('./constr_spec_model_c');
addpath('./constr_spec_model_d');
addpath('./constr_spec_model_e');

%{
    Figure 5 -- Nov. 13 2025

The point: These are big models, and identifiability is too low for the
most complex of them.
%}

n_time_avgs = 300;
line_broad = 15;


%% Calculate practical identifiability of all models on all datasets
data_dirs = {'InVivo_Control_1', 'InVivo_DAOY_1',...
             'InVivo_Control_2', 'InVivo_DAOY_2',...
             'InVivo_Control_3', 'InVivo_DAOY_3'};
% load('./Sim_Data_Output_3/simulation_data.mat');
load('./Sim_Data_Output_5/simulation_data.mat');
% model_funcs = {@model_a, @model_b, @model_c, @model_d, @model_e};
model_funcs = {@spec_mod_a_obj,@spec_mod_b_obj,@spec_mod_c_obj,@spec_mod_d_obj,@spec_mod_e_obj};
popt_keys = strings(16, length(model_funcs), length(data_dirs));
cvses = zeros(16,16, length(model_funcs), length(data_dirs));
for j = 1:length(model_funcs)

    model_func = model_funcs{j};

    figure_title = sprintf('Reconstruction_%d',j);
    full_fig = figure('Name',figure_title, 'Position',[414, 93, 434, 658]);
    ident_fig = tiledlayout(3,2, 'TileSpacing','tight', 'Padding','none');
    fontsize = 15;
    for i = 1:length(data_dirs)
        data_dir = fullfile('..\Raw_Data\', data_dirs{i});
       
        % Find the noise level of the data set
        [specs, taxis, freq_ax] = ...
            time_avg_mrs('data_dir',data_dir,...
                         'n_time_avgs',n_time_avgs,...
                         'display',0,...
                         'lb',line_broad);
        noise_sample = specs(1,10:35);  % Sample near edges but not on edges to avoid alias artifact and peak tails
        rice_std = std(noise_sample,[],'all')^2;
        gauss_var = (rice_std^2) / (2-pi/2);  % This is the gaussian variance of the noise distribution

        % These will be used for FIM identifiability
        k = sum( strlength(popts_key(j,1,:))>0 );
        t_inj = 0.5;

        % popt = squeeze( popts(j,i, 6:k) );  % First 5 elements are spectral
        % popt_key = squeeze( popts_key(j,i, 6:k) );
        % kinetic_model = @(x) model_func(x, taxis, t_inj);

        meth = readBrukerHeader( fullfile(data_dir,'method') );
        tr = meth.PVM_RepetitionTime;  % in ms
        pulse1 = meth.ExcPulse1;
        pulse1 = strrep(pulse1, '(','');
        pulse1 = strrep(pulse1, ')','');
        pulse1 = strsplit(pulse1, ',');
        fa = str2double( pulse1{3} );  % in degrees
        acqp = [tr, fa];
        popt = squeeze( popts(j,i, 1:k) );  % First 5 elements are spectral
        popt_key = squeeze( popts_key(j,i, 1:k) );
        kinetic_model = @(x) model_func(x, taxis, freq_ax, acqp);
        
        J = jacobianest( kinetic_model,popt  );
        FIM = 1/(gauss_var) * (J'*J);

        % If you want to throw out the amplitude factor
        % FIM = FIM(2:end, 2:end);
        % popt = popt(2:end);
        % popt_key = popt_key(2:end);

        covar = FIM^-1;
        cvs = covar ./ (popt*popt');
        cvs = sqrt( abs(cvs) );

        cvses(1:k,1:k, j,i) = cvs;
        popt_keys(1:k, j,i) = popt_key;

        cur_ax = nexttile(ident_fig);
        imagesc(cvs);
        axis square;
        color_lim = [0,0.75];
        clim(color_lim);
        set( cur_ax, 'XTick',1:length(popt_key), 'XTickLabel',popt_key );
        set( cur_ax, 'YTick',1:length(popt_key), 'YTickLabel',popt_key );
        xtickangle(cur_ax, 90);
        drawnow;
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
end
save('fig5_data.mat', 'cvses','popt_keys');


%% Summarize results in Figure 5 for one dataset and 3 models
models = [1,4,5];
data_set = 1;
color_lim = [0,0.75];
load('fig5_data.mat');

fig5 = figure('Name','Paper Figure 5', 'Position',[388, 267, 1253, 456]);
tiledlayout(1,length(models), 'TileSpacing','compact', 'Padding','loose');
fontsize = 25;
for i=1:length(models)
    n_spec_parms = 7;
    k = sum( strlength(popt_keys( models(i) ,1,:))>0 );
    popt_labels = popt_keys(n_spec_parms:k, models(i), data_set);
    cur_ax = nexttile;
    covar_img = cvses(n_spec_parms:k, n_spec_parms:k, models(i), data_set);
    imagesc( covar_img );
    axis square;
    clim(color_lim);
    set( cur_ax, 'XTick',1:k, 'XTickLabel',popt_labels );
    set( cur_ax, 'YTick',1:k, 'YTickLabel',popt_labels );
    set( cur_ax, 'FontSize',fontsize/2 );
    xtickangle(cur_ax, 90);
    drawnow;
end
nexttile(1);
title('Model A', 'FontSize',fontsize);
nexttile(2);
title('Model D', 'FontSize',fontsize);
nexttile(3);
title('Model E', 'FontSize',fontsize);
ax = axes(fig5, 'visible','off');
ax.Title.Visible = 'off';
ax.XLabel.Visible = 'off';
ax.YLabel.Visible = 'off';
cb = colorbar(ax, 'Position',[0.91,0.125,.02,.75]);
clim(color_lim);
cb.FontSize = fontsize / 1.25;








