close all;
clear;

addpath('../BrukerIO');
addpath('./constr_spec_model_e');

%{
    Figure 8 -- Nov. 12 2025

The point: the kinetic model gives us quantitative metrics of tumor glycolysis. 

remote run command:
nohup matlab -batch 'constr_recon_summary; exit;' >> run_log.out 2>&1 &
%}

show_figs = 0; % Turn 'off' to save figs, 'on' to see them, or 0 to not render previews

n_time_avgs = 150; % About a minute of averaging
t_inj = [3,3.5];  % Start and end of glucose infusion in minutes
line_broad = 15; % Amount of line broadening to apply in Hz
verbose = 0;
% n_fits = 1000;
n_fits = 2000; 
n_workers = 20;

poolObj = gcp('nocreate');
if isempty(poolObj)
    parpool('local', n_workers);
else
    if poolObj.NumWorkers ~= n_workers
        delete(poolObj);
        parpool('local', n_workers);
    end
end

if isstring(show_figs) || ischar(show_figs)
    fig = figure('Name','Constrained recon summary', 'Position',[1038, 312, 748, 603], 'visible',show_figs);
    fig3 = tiledlayout(5,2, 'TileSpacing','tight', 'Padding','none');
end
fontsize = 15;

data_dirs = {'InVivo_Control_1', 'InVivo_DAOY_1',...
             'InVivo_Control_2', 'InVivo_DAOY_2',...
             'InVivo_Control_3', 'InVivo_DAOY_3',...
             'InVivo_Control_4', 'InVivo_DAOY_4',...
             'InVivo_Control_5', 'InVivo_DAOY_5'}; 

tic;
fprintf('Starting analysis with n_fits=%d...\n', n_fits);
popts = zeros( length(data_dirs),5 );
all_curves = cell( length(data_dirs),1 );
for i = 1:length(data_dirs)
    data_dir = fullfile('../Raw_Data/', data_dirs{i});
    method = readBrukerHeader( fullfile(data_dir,'method') );
   
    % Kinetic constrained spectral fitting
    t_inj = 0.5;
    [specs,fit_specs, conc_curves,taxis,ppm_ax, popt,popt_key] = ...
        constr_recon_mod_e(data_dir, n_time_avgs, line_broad, verbose, 0.5, n_fits);
    % [specs,fit_specs, conc_curves,taxis,ppm_ax, popt,popt_key] = ...
    %     constr_recon_mod_d(data_dir, n_time_avgs, line_broad, verbose, 0.5, n_fits);
    all_curves{i} = conc_curves;
    popts( i,: ) = popt(end-4:end);
    elapsed = toc;
    fprintf('\tFinished dataset %d / %d after %.0f min or %.2f hrs\n', i, length(data_dirs), elapsed/60, elapsed/60/60);

    if isstring(show_figs) || ischar(show_figs)
        nexttile(fig3);
        plot(taxis, conc_curves(1,:), 'g-', 'LineWidth',2, 'DisplayName','[Glc.]');
        hold on;
        plot(taxis, conc_curves(2,:), 'b-', 'LineWidth',2, 'DisplayName','[HDO]');
        hold off; 
        grid on;
        xlim([-3,60]);
        ylim([0,5*max(conc_curves(1,:))]);
        drawnow;
    end
end

if isstring(show_figs) || ischar(show_figs)
    nexttile(1);
    title('Healthy Models', 'FontSize',fontsize);
    % ylabel('Conc. (mM)', 'FontSize',fontsize);
    nexttile(2);
    title('DAOY Models', 'FontSize',fontsize);
    nexttile(3);
    % ylabel('Conc. (mM)', 'FontSize',fontsize);
    ylabel('Concentration (mM)', 'FontSize',fontsize);
    nexttile(5);
    % ylabel('Conc. (mM)', 'FontSize',fontsize);
    xlabel('Time (min)', 'FontSize',fontsize);
    nexttile(6);
    xlabel('Time (min)', 'FontSize',fontsize);
    legend('FontSize',fontsize/1.5);
    savefig(fig, 'fits_summary.fig');
end


%%
if isstring(show_figs) || ischar(show_figs)
    fig = figure('Name','Kinetic POPT Summary', 'Position',[10, 303, 1133, 420], 'visible',show_figs);
    fontsize = 15;
    tiledlayout(1,5, 'TileSpacing','tight','Padding','tight'); 
    
    for parm_to_plot = 1:5
        nexttile;
        for i = 1:length(data_dirs)
            if i==1 || i==4
                marker = 'k+';
            elseif i==2 || i==5
                marker = 'k*';
            else
                marker = 'ko';
            end
            hold on;
            plot(rem(i+1,2)+1, popts(i,parm_to_plot), marker, 'MarkerSize',10);
            xlim([0,3]);
            title(popt_key(parm_to_plot+5), 'FontSize',fontsize);
        end
    end
    savefig(fig, 'popts_prelim.fig'); 
end


%%
save('kinetic_parms.mat',...
    'data_dirs', 'popts', 'popt_key',...
    'taxis', 'all_curves');
elapsed_time = toc;
mins = elapsed_time / 60;
hrs = mins / 60;
fprintf('Successfully wrote simulation data to disk!\nTotal runtime: %.0f min or %.2f hrs\n',...
    mins, hrs);

% figure8;
