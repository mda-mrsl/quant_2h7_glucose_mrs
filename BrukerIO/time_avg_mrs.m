function [specs, taxis, ppm_axis] = time_avg_mrs(varargin)

%{
      Updated November 6th 2025

Read in Bruker data from a SINGLEPULSE acquisition and bin it to get
interesting metabolic information.

Accounts for steady state magnetization scaling of metabolites
%}


% Set default values for input arguments
options.data_dir = '';
options.save_dir = '';
options.n_time_avgs = 360;
options.phi0 = 0;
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
% fprintf('Averaging %d reps for %d time points or a bin width of %.2f min\n',...
%     n_avgs, ntp, tr*n_avgs/1000/60);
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
specs = fliplr(specs);
specs = abs(specs); % <--- Comment if you want the complex spectra !!!
specs = specs / max( real(specs), [], 'all');
[~,hdo_peak] = max( real(specs(end-1,:)) );
ppm_axis = ppm_axis - ppm_axis(hdo_peak) + 4.7; % <-- Put HDO at 4.7 PPM
taxis = 0:ntp-1;
taxis = taxis *(tr*n_avgs)/1000/60; 
taxis = taxis - t_inj(1); % Set t=0 at the start of the injection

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


%% Save variables relevant to kinetic fitting
if save_dir == ""
    % save_dir = sprintf('new_pk_data_%dpnts.mat', ntp);
    % data_file = fullfile('./', save_dir);
else
    data_file = fullfile('./', save_dir);
    save( data_file,...
    't_inj','taxis','specs');
end



