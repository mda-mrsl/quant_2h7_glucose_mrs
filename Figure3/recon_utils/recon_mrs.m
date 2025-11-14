function [pk_data, taxis, popt] = recon_mrs(varargin)

%{
      Updated September 17th 2025

This is a glorified wrapper function that calls the spectral fitting
routine, and converts the output to something that looks more like the
kinetic data we're used to.

Accounts for steady state magnetization scaling of metabolites
%}

% T1 Measurements for steady state correction later
T1_hdo = 245; % ms (from measurement on Sep 14th)
T1_d7g = 35;  % ms (from measurement on Sep 1th)

% Set default values for input arguments
options.data_dir = '';
options.save_dir = '';
options.n_time_avgs = 360;
options.phi0 = -0.8;
options.display = 1;
options.t_inj = [3.0, 3.5];
options.hdo_fwhm = 1.75;
options.lb = 15;

% Checking for valid use of optional arguments
for i = 1:2:nargin
    if ~ischar(varargin{i})
        fprintf('\n >:( \n');
        return;
    end
    if ~isfield(options, varargin{i})
        fprintf('\n >:-( \n');
        return;
    end
    options.(varargin{i}) = varargin{i+1}; % Actually read input args into options struct
end
data_path = options.data_dir;
save_dir = options.save_dir;
n_avgs = options.n_time_avgs;
phi0 = options.phi0;
display = options.display;
t_inj = options.t_inj;
hdo_fwhm = options.hdo_fwhm;
lb = options.lb;


%% Read in MRS
if ~isfolder( data_path )
    data_dir = 'C:\Users\rboyce\OneDrive - Inside MD Anderson\Documents\Raw_Data\bruker7t\';
    data_path = uigetdir( data_dir );
end

method = readBrukerHeader( fullfile(data_path,'method') );
n_pnts = method.PVM_SpecMatrix;
n_reps = method.PVM_NRepetitions;
tr = method.PVM_RepetitionTime;
sw = method.PVM_SpecSW;
ppm_axis = linspace(-sw/2, sw/2, n_pnts);

f = fopen( fullfile(data_path,'fid'), 'r' );
raw = fread(f, inf, 'int32');
raw = raw(1:2:end) + 1i*raw(2:2:end);
fclose(f);

% Reshape into each repetition and average over time
fids = reshape(raw, [length(raw)/n_reps,n_reps]);
fids = [fids(method.PVM_DigShift+1:end,:) ; zeros(method.PVM_DigShift,n_reps)]';

ntp = n_reps / n_avgs;
fprintf('Averaging %d reps for %d time points or a bin width of %.2f min\n',...
    n_avgs, ntp, tr*n_avgs/1000/60);
binned = reshape(fids, n_avgs,[],n_pnts);
binned = mean(binned, 1);
s = size(binned);
binned = reshape( binned, [s(2:end)] );


%% Phase correction
% Average all of the pre-injection points to find phase correction factor
pre_inj_t = floor( t_inj(1) / tr *1000*60 );
pre_inj_fid = squeeze(mean( fids(1:pre_inj_t,:) ,1));
pre_inj_spec = fftshift(fft( pre_inj_fid ));

[~,max_loc] = max( abs(real(pre_inj_spec)) );
pre_inj_spec = pre_inj_spec * exp( 1j*phi0 );

if real(pre_inj_spec(max_loc)) < 0
    pre_inj_spec = pre_inj_spec*-1;
    binned = binned * -1;
end

if display > 1
    figure('Name','Pre-Injection Phase', 'Position',[52, 558, 1328, 420]);
    tiledlayout(1,3, 'TileSpacing','tight', 'Padding','none');
    nexttile;
    plot( real(pre_inj_spec), 'k' );
    title('Real / Absorptive');
    nexttile;
    plot( imag(pre_inj_spec), 'r');
    title('Imag / Dispersive'); 
    nexttile;
    plot( angle(pre_inj_spec)/pi ); 
    title('Angle');
    drawnow;
end

% Line broadenig
tacq = linspace(0, method.PVM_DigDur, n_pnts) / 1000;  % Acquisition taxis in seconds
binned = binned .* exp(-tacq * pi/2 * lb);

% Fourier transform
specs = fft(binned,[],2);
specs = fftshift(specs,2);
specs = specs .* exp(1i*phi0); % Manual zero-order phase correction

if display > 1
    figure('Name','First time point', 'Position',[46, 51, 560, 420]); 
    plot(real( specs(1,:) ), 'k-');
    hold on; 
    plot(imag( specs(1,:) ), 'r-');
end


% Make montage of spectra
specs = fliplr(specs); % <-- to account for the different convention between MATLAB and python
specs = abs(specs); % <--- Comment if you want the complex spectra !!!
specs = specs / max( real(specs), [], 'all');
[~,hdo_peak] = max( real(specs(end-1,:)) );
ppm_axis = ppm_axis - ppm_axis(hdo_peak) + 4.7; % <-- Put HDO at 4.7 PPM
taxis = 0:ntp-1;
taxis = taxis *(tr*n_avgs)/1000/60; 

layout_1 = ceil( sqrt(ntp) ); 
layout_2 = ceil( ntp/layout_1 );
if display > 1
    figure('Name','Real Data Summary', 'Position', [951, 65, 954, 920])
    tiledlayout(layout_1,layout_2, 'TileSpacing','tight','Padding','none');
    fontsize = 10*8/layout_1;
    for r = 1:ntp
        nexttile;
        plot(ppm_axis, real( specs(r,:) ), 'k-');
        ax = gca;
        ylim([0,1]);
        xlim([0,10]);
        ax.XTick = [];
        ax.YTick = [];
        set(ax, 'xdir', 'reverse');
        time_note = sprintf('t = %.2f min', taxis(r));
        time_note = text(9,0.2, time_note, 'FontSize',fontsize, 'FontWeight','bold');
        time_note.Rotation = 90;
    end
    drawnow;
end


%% Spectral fitting each time point
% Set injection time to t=0
taxis = taxis + taxis(2)/2; % Move to center of the bin for plotting
taxis = taxis - t_inj(1);
t_inj = t_inj - t_inj(1);

tic;
[fit_specs, popt, pk_data] = fit_all_spectra(specs, ppm_axis, taxis, hdo_fwhm);
fit_time = toc;
fprintf('\tTotal spectral fitting time: %.2f min\n\n', fit_time/60);

if display
    figure('Name','Fitted Data Summary', 'Position',[951, 65, 954, 920])
    tiledlayout(layout_1,layout_2, 'TileSpacing','tight','Padding','none');
    fontsize = 10*8/layout_1;
    for r = 1:ntp
        nexttile;
        plot(ppm_axis, real( specs(r,:) ), 'k-',...
            'LineWidth',1.25);
        hold on; 
        plot(ppm_axis, real( fit_specs(r,:) ), 'r-',...
            'LineWidth',0.75);
        hold off;
        ax = gca;
        ylim([0,1]);
        xlim([0,10]);
        ax.XTick = [];
        ax.YTick = [];
        set(ax, 'xdir', 'reverse');
        time_note = sprintf('t = %.2f min', taxis(r));
        time_note = text(9,0.2, time_note, 'FontSize',fontsize, 'FontWeight','bold');
        time_note.Rotation = 90;
    end
end

if display > 1
    d7g_filter = normpdf(ppm_axis, 3.6, 0.5);
    d7g_filter = d7g_filter / max(d7g_filter);
    hdo_filter = normpdf(ppm_axis, 4.7, 0.3);
    hdo_filter = hdo_filter / max(hdo_filter);

    double_gauss_filter = d7g_filter + hdo_filter;  % Gaussian filter to prioritize center of spectra fits
    gauss_filter = hdo_filter;

    figure('Name','Gaussian filter demo');
    tiledlayout(1,2, 'TileSpacing','tight', 'Padding','none');

    nexttile;
    plot(ppm_axis, specs(1,:), 'k-',...
        'LineWidth',1.25);
    hold on;
    plot(ppm_axis, gauss_filter, 'g-',...
        'LineWidth',0.75);
    xlabel('PPM');

    nexttile;
    plot(ppm_axis, specs(end-5,:), 'k-',...
        'LineWidth',1.25);
    hold on;
    plot(ppm_axis, double_gauss_filter, 'g-',...
        'LineWidth',0.75);
    hold off; 
    xlabel('PPM');

    
end

% Account for different steady state magnetization of metabolites
tr = method.PVM_RepetitionTime;  % in ms
pulse1 = method.ExcPulse1;
pulse1 = strrep(pulse1, '(','');
pulse1 = strrep(pulse1, ')','');
pulse1 = strsplit(pulse1, ','); 
fa = str2double( pulse1{3} );    % in deg
sf_d7g = (1-exp(-tr/T1_d7g)) / (1 - cosd(fa)*exp(-tr/T1_d7g));
sf_hdo = (1-exp(-tr/T1_hdo)) / (1 - cosd(fa)*exp(-tr/T1_hdo));
pk_data(1,:) = pk_data(1,:) * sf_hdo / sf_d7g; % See Chen 2025 Quantitative mapping of key glucose metabolic rates in the human brain...

% Normalize to HDO NA peak, then subtract it off 
pk_data(1,:) = pk_data(1,:) / 7; % Account for the increased deuteration of glucose
pre_inj_hdo = mean( pk_data(2, taxis<0 ) );
pk_data = pk_data / pre_inj_hdo * 13.7;  % mM See Chen 2017 Quantitative assessment of brain glucose metabolic rates in vivo...
pk_data(2,:) = pk_data(2,:) - 13.7;      % Subtract off NA HDO to model exogenous HDO 
% pk_data = pk_data / max(pk_data, [], 'all');

if display
    % Plot summary data for inspection
    figure('Name','Time Evolution Data','Position',[104, 49, 817, 420]);
    tiledlayout(1,1, 'Padding','none');
    nexttile;
    fontsize = 15;
    linewidth = 1.25;
    plot(taxis, pk_data(1,:), 'kx',...
        'DisplayName','D7-G Signal', 'MarkerSize',fontsize*0.9, 'LineWidth',linewidth);
    hold on;
    plot(taxis, pk_data(2,:), 'b.',...
        'DisplayName','HDO Signal', 'MarkerSize',fontsize*0.9);
    area(t_inj, ones(size(t_inj)),...
        'DisplayName','Injection Window', 'FaceColor','r', 'FaceAlpha',0.5);
    hold off; 
    xlabel('Time (min)', 'FontSize',fontsize);
    ylabel('Concentration (mM)', 'FontSize',fontsize);
    grid on;
    xlim([taxis(1)-3,taxis(end)+3])
    legend('FontSize',fontsize, 'Location','southeast');
    drawnow;
end


%% Save variables relevant to kinetic fitting
if save_dir == ""
    save_dir = sprintf('new_pk_data_%dpnts.mat', ntp);
    data_file = fullfile('./', save_dir);
else
    data_file = fullfile('./', save_dir);
end
save( data_file,...
    'pk_data','t_inj','taxis','popt','fit_specs','specs');


