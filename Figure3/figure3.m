clear;
close all;

addpath('../BrukerIO');

%{
    Figure 3 -- Nov. 10 2025

The point: Adding in some priors, we can improve the artifacts, but not
completely eliminate them.

Animal data index: 
Control 1: 20250512_102009 rtb_mice #19 -- Scan 10
Control 2: 20250523_121509 rtb_mice #21 -- Scan 10
Control 3: 20250523_161926 rtb_mice #22 -- Scan 11
DAOY 1: 20250408_114246 rtb_mice #12 -- Scan 18
DAOY 2: 20250504_114346 rtb_mice #16 -- Scan 12
DAOY 3: 20250504_155847 rtb_mice #17 -- Scan 9
%}

na_conc = 12.24; % mM -- 15.3 * 0.8
n_time_avgs = 300; % About a minute of averaging
t1_hdo = 250;  % ms
t1_d7g = 60;   % ms
t_inj = [3,3.5];  % Start and end of glucose infusion in minutes
line_broad = 15; % Amount of line broadening to apply in Hz

figure('Name','Paper Figure 3', 'Position',[1038, 312, 748, 603]);
fig3 = tiledlayout(3,2, 'TileSpacing','tight', 'Padding','none');
fontsize = 15;

data_dirs = {'InVivo_Control_1', 'InVivo_DAOY_1',...
             'InVivo_Control_2', 'InVivo_DAOY_2',...
             'InVivo_Control_3', 'InVivo_DAOY_3'}; 

spike_amp = zeros(1,length(data_dirs));
for i = 1:length(data_dirs)
    data_dir = fullfile('..\Raw_Data\', data_dirs{i});
    method = readBrukerHeader( fullfile(data_dir,'method') );
    tr = method.PVM_RepetitionTime;
    pulse1 = method.ExcPulse1;
    pulse1 = strrep(pulse1, '(','');
    pulse1 = strrep(pulse1, ')','');
    pulse1 = strsplit(pulse1, ','); 
    fa = str2double( pulse1{3} ); % degrees

    [specs, taxis, ppm_ax] = time_avg_mrs('data_dir',data_dir,...
                                          'n_time_avgs',n_time_avgs,...
                                          'display',0,...
                                          'lb',line_broad);
   
    % Spectral fitting
    [n_specs,~] = size(specs);
    n_fits = 1;
    jbopts = optimset('display','off');
    guess = [1.5,4.7,   1,0];
    lb    = [0.1,4.5, .1,-.5];
    ub    = [  5,4.9,   5,.5];
    guess = [guess(:)', .5*ones(1,n_specs*2)];
    lb    = [lb(:)',      zeros(1,n_specs*2)];
    ub    = [ub(:)',    75*ones(1,n_specs*2)]; 
    bestresid = Inf;
    for j=1:n_fits
        p0 = guess*10 .* rand(size(guess));
        [fits, resid] = lsqnonlin(@(x) spec_obj(0,ppm_ax,taxis, x, abs(specs)),...
            p0, lb, ub, jbopts);
        if resid < bestresid
            bestresid = resid;
            bestfits = fits;
        end
    end
    popt = bestfits;
    fit_specs = spec_obj(0,ppm_ax, taxis, popt);

    % fig = figure('Name', 'Preliminary recon test');
    % plot_spectra(fig, specs, ppm_ax, fit_specs);
    % drawnow;

    hdos = popt(5:2:end);
    d7gs = popt(6:2:end);
    
    % Normalize to NA HDO and account for saturation effects
    na_auc = mean( hdos(taxis<0) );
    sf_d7g = (1-exp(-tr/t1_d7g)) / (1-exp(-tr/t1_d7g)*cosd(fa));
    sf_hdo = (1-exp(-tr/t1_hdo)) / (1-exp(-tr/t1_hdo)*cosd(fa));
    d7g_concs = d7gs./na_auc / sf_d7g * sf_hdo * na_conc / 7;
    hdo_concs = hdos./na_auc * na_conc;
    hdo_concs = hdo_concs - na_conc;

    nexttile(fig3);
    plot(taxis, hdo_concs, 'bo-', 'LineWidth',1.25, 'MarkerSize',3, 'DisplayName','[HDO]');
    hold on;
    plot(taxis, d7g_concs, 'go-', 'LineWidth',1.25, 'MarkerSize',3, 'DisplayName','[Glc]');
    xlim([-3,60]);
    ylim([min([d7g_concs,hdo_concs]-0.05,[],'all'), max([d7g_concs,hdo_concs],[],'all')*1.05]);
    hold off;
    grid on;
    drawnow;
    
    [~,inj_time] = min( abs(taxis) ); 
    spike_amp(i) = hdo_concs(inj_time+1) - hdo_concs(inj_time-1);

end
nexttile(1);
title('Healthy Models', 'FontSize',fontsize);
% ylabel('Conc. (mM)', 'FontSize',fontsize);
nexttile(2);
title('Tumor Models', 'FontSize',fontsize);
nexttile(3);
% ylabel('Conc. (mM)', 'FontSize',fontsize);
ylabel('Concentration (mM)', 'FontSize',fontsize);
nexttile(5);
% ylabel('Conc. (mM)', 'FontSize',fontsize);
xlabel('Time (min)', 'FontSize',fontsize);
nexttile(6);
xlabel('Time (min)', 'FontSize',fontsize);
legend('FontSize',fontsize/1.5, 'Location','NorthWest');

% Add artifact annotations
annotation('arrow', [.15,.1],[.785,.725], 'Color','r', 'LineWidth',2);    % tile 1
annotation('arrow', [.15,.1],[.425,.425], 'Color','r', 'LineWidth',2);    % tile 3
annotation('arrow', [.15,.1],[.1,.1], 'Color','r', 'LineWidth',2);        % tile 5