close all;
clear;

addpath('../BrukerIO');
addpath('./constr_spec_model_a');
addpath('./constr_spec_model_b');
addpath('./constr_spec_model_c');
addpath('./constr_spec_model_d');
addpath('./constr_spec_model_e');

%{
    Nov. 13 2025

Script to analyze the practical identifiability of model parameters. This
writes a data file that will eventually be read in by figure5.m and
figure6.m for different analyses. 

Saves to an output directory called Sim_Data_Output

remote run command:
nohup matlab -batch 'constr_recon_summary; exit;' >> run_log.out 2>&1 &
%}

n_time_avgs = 150; % About a minute of averaging
line_broad = 15; % Amount of line broadening to apply in Hz
verbose = 0;
n_fits = 10000;
n_workers = 20;  % <-- How much parallelization do you want to use? n_workers <= n_fits 


show_figs = 0; % Turn 'off' to save figs, 'on' to see them, or 0 to not render previews


data_dirs = {'InVivo_Control_1', 'InVivo_DAOY_1',...
             'InVivo_Control_2', 'InVivo_DAOY_2',...
             'InVivo_Control_3', 'InVivo_DAOY_3'}; 
reconstructions = {@constr_recon_mod_a,...
                   @constr_recon_mod_b,...
                   @constr_recon_mod_c,...
                   @constr_recon_mod_d,...
                   @constr_recon_mod_e};

base_name = 'Sim_Data_Output';
folder_name = base_name;
count = 1;
while exist(folder_name, 'dir')
    folder_name = sprintf('%s_%d', base_name, count);
    count = count + 1;
end
mkdir(folder_name);


poolObj = gcp('nocreate');
if isempty(poolObj)
    parpool('local', n_workers);
else
    if poolObj.NumWorkers ~= n_workers
        delete(poolObj);
        parpool('local', n_workers);
    end
end


tic;
fprintf('Beginning simulations with %d fit repeats and %d CPUs...\n', n_fits, n_workers);
popts = zeros(length(reconstructions),length(data_dirs),16);
popts_key = strings( size(popts) );
rsses = zeros( length(reconstructions),length(data_dirs) );
for j = 1:length(reconstructions)

    recon_func = reconstructions{j};

    if isstring(show_figs) || ischar(show_figs)
        figure_title = sprintf('Reconstruction_%d',j);
        full_fig = figure('Name',figure_title, 'Position',[1038, 312, 748, 603], 'visible',show_figs);
        recon_fig = tiledlayout(3,2, 'TileSpacing','tight', 'Padding','none');
    end
    fontsize = 15;
    for i = 1:length(data_dirs)
        data_dir = fullfile('../Raw_Data/', data_dirs{i});
       
        % Find the noise level of the data set
        [specs, ~,~] = ...
            time_avg_mrs('data_dir',data_dir,...
                         'n_time_avgs',n_time_avgs,...
                         'display',0,...
                         'lb',line_broad);
        noise_sample = specs(1,10:35);  % Sample near edges but not on edges to avoid alias artifact and peak tails
        rice_var = std(noise_sample,[],'all')^2;
        gauss_var = rice_var / (2-pi/2);  % This is the gaussian variance of the noise distribution

        % Kinetic constrained spectral fitting
        t_inj = 0.5;  % Injection took 30 sec (0.5 min)
    
        [specs,fit_specs, conc_curves,taxis,ppm_ax, popt,popt_key] = ...
            recon_func(data_dir, n_time_avgs, line_broad, verbose, 0.5, n_fits);

        % These will be used for FIM identifiability
        popts(j,i, 1:length(popt)) = popt;
        popts_key(j,i, 1:length(popt)) = popt_key;
        
        % These will be used for information theoretic model selection
        [ntp,~] = size(specs);
        rss = sum( (specs-abs(fit_specs)).^2, 'all' );
        rsses(j,i) = rss;

        if isstring(show_figs) || ischar(show_figs)
            nexttile(recon_fig);
            plot(taxis, conc_curves(1,:), 'g-', 'LineWidth',2, 'DisplayName','[Glc.]');
            hold on;
            plot(taxis, conc_curves(2,:), 'b-', 'LineWidth',2, 'DisplayName','[HDO]');
            hold off; 
            grid on;
            xlim([-3,60]);
            drawnow;
    
            fig = figure('Name',data_dirs{i}, 'Position',[96, 173, 840, 763], 'visible',show_figs);
            plot_spectra(fig, specs, ppm_ax, abs(fit_specs));
            save_file = sprintf('./%s/%s.fig', folder_name, data_dirs{i});
            savefig(fig, save_file);
        end

        elapsed = toc;
        fprintf('\t\tFinished dataset %d / %d      (%.0f min or %.2f hrs)\n', i, length(data_dirs), elapsed/60, elapsed/60/60);
    end
    
    if isstring(show_figs) || ischar(show_figs)
        nexttile(recon_fig,1);
        title('Healthy Models', 'FontSize',fontsize);
        nexttile(recon_fig,2);
        title('DAOY Models', 'FontSize',fontsize);
        nexttile(recon_fig,3);
        ylabel('Concentration (mM)', 'FontSize',fontsize);
        nexttile(recon_fig,5);
        xlabel('Time (min)', 'FontSize',fontsize);
        nexttile(recon_fig,6);
        xlabel('Time (min)', 'FontSize',fontsize);
        legend('FontSize',fontsize/1.5);
        save_file = sprintf('./%s/%s.fig', folder_name, figure_title);
        savefig(full_fig, save_file);
    end
        fprintf('\tFinished model %d / %d\n', j, length(reconstructions));
end

delete( gcp('nocreate') );


save_file = sprintf('./%s/simulation_data.mat', folder_name);
save(save_file, 'popts', 'popts_key', 'rsses');

elapsed_time = toc;
fprintf('Finished! Total runtime: %.2f hrs or %.2f min\n', elapsed_time/60/60, elapsed_time/60);
fprintf('\nSaved to folder: %s\n', save_file);
