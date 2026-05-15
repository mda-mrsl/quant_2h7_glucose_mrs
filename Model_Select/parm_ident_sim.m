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

n_time_avgs = 150;
line_broad = 15;


%% Calculate practical identifiability of all models on all datasets
tic; 
data_dirs = {'InVivo_Control_1', 'InVivo_DAOY_1',...
             'InVivo_Control_2', 'InVivo_DAOY_2',...
             'InVivo_Control_3', 'InVivo_DAOY_3'};
load('./Sim_Data_Output_1/simulation_data.mat');
% load('./Sim_Data_Output_8/simulation_data.mat');
% model_funcs = {@model_a, @model_b, @model_c, @model_d, @model_e};
% popt_keys = strings(16, length(model_funcs), length(data_dirs));
% cvses = zeros(16,16, length(model_funcs), length(data_dirs));
model_funcs = {@spec_mod_a_obj,@spec_mod_b_obj,@spec_mod_c_obj,@spec_mod_d_obj,@spec_mod_e_obj};
popt_keys = strings(16, length(model_funcs), length(data_dirs));
cvses = zeros(16,16, length(model_funcs), length(data_dirs));
skewing_angles = zeros(length(model_funcs), length(data_dirs));
tic;
fprintf('Starting parameter identifiability calculations...\n'); 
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
        % popt = squeeze( popts(j,i, 6:k) );
        % popt_key = squeeze( popts_key(j,i, 6:k) );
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


        % Calculate the skewing angle from "Two new methods to assess PK..."
        %   May or may not actually use this metric
        ks = k-6;
        S = J(:,6:end);
        num = det( S'*S);
        den = prod( sum(S.^2,1) );
        skewing_angle = (num/den) ^ (1 / (2*ks-2));
        skewing_angles( j,i ) = skewing_angle;

        cur_ax = nexttile(ident_fig);
        imagesc(cvs);
        axis square;
        color_lim = [0,0.75];
        clim(color_lim);
        set( cur_ax, 'XTick',1:length(popt_key), 'XTickLabel',popt_key );
        set( cur_ax, 'YTick',1:length(popt_key), 'YTickLabel',popt_key );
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

