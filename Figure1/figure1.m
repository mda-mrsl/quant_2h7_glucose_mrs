clear;
close all

addpath('../BrukerIO');

%{
    Figure 1 -- Nov. 5 2025

The point: If you don't account for anomeric 2H in your analysis, you're
gonna have a bad time. 

Panel A: Show the peaks that make up and in vivo spectrum.
Panel B: Simulation to show how naive analysis can produce artifacts.
Panel C: Run a naive analysis on in vivo data to demonstrate the same artifacts. 
%}


figure('Name','Paper Figure 1', 'Position',[334, 425, 851, 420])
tiledlayout(2,2, 'TileSpacing','tight', 'Padding','none');
fontsize = 20;


%% Read in data for Panel A
glc_dir = '../Raw_Data/Glc_Spec';   % Containing acquisition of 0.5M D7-Glc. on 7T MRI  (20250515 Scan 7)
hdo_dir = '../Raw_Data/Hdo_Spec';   % Containing in vivo NA HDO on 7T MRI  (20250318 Scan 16)
comb_dir = '../Raw_Data/Comb_Spec'; % Containing in vivo Glc. + HDO on 7T MRI (20250512 Scan 10)

data_files = {hdo_dir, glc_dir, comb_dir};
cols       = {'b-',     'g-',     'k-'};
names      = {'HDO',   'Glc.', 'Combined'};
shifts     = [4.7,      3.28,      3.5];
norm_fac   = [1.3,       1.2,        1];

nexttile(1, [2,1]);
hold on;
for i = 1:length(data_files)
    data_dir = data_files{i};
    method = readBrukerHeader( fullfile(data_dir,'method') );
    fid_size = method.PVM_DigNp;
    dig_filter = method.PVM_DigShift;    
    ppm_ax = linspace(-method.PVM_SpecSW/2, method.PVM_SpecSW/2, fid_size);
    n_reps = method.PVM_NRepetitions;
    % Read in raw ADC data
    f = fopen( fullfile(data_dir,'fid'), 'r' );
    raw = fread(f, inf, 'int32');
    raw = raw(1:2:end) + 1i*raw(2:2:end);
    fclose(f);
    % For the combined spectrum, average half of the repetitions
    raw = reshape(raw, [fid_size, n_reps]);
    raw = squeeze( mean(raw, 2) );
    % Remove Bruker digital ADC filter and zero pad back up to resolution
    fid = [raw(dig_filter+1:end); zeros(dig_filter,1)];
    % Finally Fourier transform and take magnitude
    spec = fftshift( fft(fid) );
    spec = abs(spec);
    spec = spec / max(spec);
    spec = spec / norm_fac(i);
    % Shift the PPM axis according to the spectral shape reported in Duerk's chapter
    [~,max_loc] = max(spec);
    ppm_ax = ppm_ax - ppm_ax(max_loc) + shifts(i); 
    plot(ppm_ax,spec, cols{i}, 'LineWidth',2, 'DisplayName',names{i});
end
xlim([-2,10]);
ylim([0,1.05]);
grid on;
set(gca, 'XDir','Reverse');
xlabel('\delta (^2H PPM)', 'FontSize',fontsize, 'FontWeight','bold');
legend('FontSize',fontsize/1.5);


%% Read in simulation results for Panel B
load('panelb_sim_20251106.mat');

nexttile(2);
dotted = plot(taxis, assumed_d7g, 'g:', 'LineWidth',2, 'DisplayName','Assumed Amplitude');
hold on; 
plot(taxis, assumed_hdo, 'b:', 'LineWidth',2);
plot(taxis, fit_hdo, 'b-', 'LineWidth',2);
solid = plot(taxis, fit_d7g, 'g-', 'LineWidth',2, 'DisplayName','Fitted Amplitude');
hold off;
xlim([-6, 60]);
ylim([0,1.05]);
grid on;
legend([dotted;solid], 'FontSize',fontsize/1.5);


%% Read in data and run analysis for Panel C
[specs, taxis, ppm_ax] = time_avg_mrs('data_dir',comb_dir, 'lb',15, 't_inj',[3.0,3.5], 'n_time_avgs',300);

n_fits = 5;
jbopts = optimset('display','off');
guess = [ 1.5,4.7,  1.7, 3.5 ];
lb    = [ .1,4.5,   0.1, 3.0];
ub    = [ 5 ,4.9,   5.0, 3.9];
guess = [guess(:)', .5*ones(1,length(taxis)*2)];
lb    = [lb(:)',      zeros(1,length(taxis)*2)];
ub    = [ub(:)',   999*ones(1,length(taxis)*2)];
bestresid = Inf;
for i = 1:n_fits
    p0 = guess*10 .* rand(size(guess));
    [fits, resid] = lsqnonlin(@(x) spec_obj(0,ppm_ax,taxis, x, specs),...
        p0, lb, ub, jbopts);
    if resid < bestresid
        bestresid = resid;
        bestfits = fits;
    end
end
popt = bestfits;
[fit_specs] = spec_obj(0,ppm_ax,taxis, popt);

hdo_curve = popt(5:2:end);
d7g_curve = popt(6:2:end);

% Account for natural abundance and HDO steady state saturation effects
t1 = 250; % ms
tr = 205; % ms
fa = 51;  % Degrees
sf_hdo = (1-exp(-tr/t1)) / (1-cosd(fa)*exp(-tr/t1));
hdo_curve = hdo_curve/sf_hdo;
hdo_curve = hdo_curve - mean(hdo_curve(taxis < 0));
hdo_curve = hdo_curve / max(d7g_curve);
d7g_curve = d7g_curve / max(d7g_curve);

nexttile(4);
plot(taxis, hdo_curve, 'b-', 'LineWidth',2);
hold on;
plot(taxis, d7g_curve, 'g-', 'LineWidth',2);
hold off;
xlabel('Time (min)', 'FontSize',fontsize, 'FontWeight','bold');
xlim([-6,60]);
ylim([0,1.05]);
grid on;

% fig = figure('Name','Dummy Check');
% plot_spectra(fig, specs, ppm_ax, fit_specs)




