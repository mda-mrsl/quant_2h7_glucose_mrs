close all;
clear; 

addpath('../BrukerIO');

%{
    Figure 2 -- Nov. 6 2025

The point: We can get pretty close to the right answer for the
concentration if we...
    - Weight the residuals
    - Account for the shape of D7G
    - Account for steady state magnetization saturation of HDO
    - Normalize to the Natural Abundance signal 

%}

data_dir = '..\Raw_Data\NMR_Conc_Exp\';  % From NMR dillution experiment 20251031
% data_dir = 'C:\Users\rboyce\OneDrive - Inside MD Anderson\Documents\Raw_Data\nmr300\20251031_remedial_HDO\';
scans = {'8','7','6','5','4','3'};
concs = [ 0,  3,  6,  9,  12, 15];  % mM -- measured

lb = 55;
% na_conc = 8.9;
% na_conc = 12.1; % Range given by de Graaf in Back to the Future
na_conc = 10.12;  % find a reference?
% na_conc = 11.7;
% na_conc = 17.2;  % Wei Chen


%% Read in and transform raw data

first_method = readBrukerHeader( fullfile(data_dir,scans{1},'acqu') );
fid_size = floor(first_method.TD / 2);

n_conc = length(concs);
nmr_specs = zeros(n_conc, fid_size);
specs = zeros(n_conc, fid_size);
n_conc = length(scans);
for i=1:n_conc
    scan_dir = scans{i};
    read_dir = fullfile( data_dir, scan_dir );
    meth = readBrukerHeader( fullfile(read_dir,'acqu') );
    raw = readBrukerFid( read_dir );
    
    fid_size = floor(meth.TD/2);
    taxis = linspace(0, meth.TE, fid_size);  % ms
    ppm_ax = linspace(-meth.SW/2, meth.SW/2, fid_size);

    % Apply line broadening
    taxis = taxis / 1000;
    decay = exp( -taxis * lb * pi / 2 );
    fid = raw .* decay';

    nmr_spec = fftshift( fft(raw) );
    nmr_specs(i,:) = abs(nmr_spec);
    spec = fftshift( fft(fid) );
    specs(i,:) = abs(spec);
end
specs = specs / max(specs, [], 'all');
nmr_specs = nmr_specs / max(nmr_specs, [], 'all');
% nmr_specs = nmr_specs / sum(specs, 'all');



%% Spectral fitting
n_fits = 10;
jbopts = optimset('display','off');
guess = [ 1.5,4.7,   1, 0 ];
lb    = [ .1,4.5,  .1,-.5];
ub    = [ 5 , 4.9, 5, .5];
guess = [guess(:)', .5*ones(1,n_conc*2)];
lb    = [lb(:)',      zeros(1,n_conc*2)];
ub    = [ub(:)',    75*ones(1,n_conc*2)];
bestresid = Inf; 
for i=1:n_fits
    p0 = guess*10 .* rand(size(guess));
    [fits, resid] = lsqnonlin(@(x) spec_obj(0,ppm_ax, concs, x, abs(specs)),...
        p0, lb, ub, jbopts);
    if resid < bestresid
        bestresid = resid;
        bestfits = fits;
    end
end
popt = bestfits;
[fit_specs, ind_peaks] = spec_obj(0, ppm_ax, concs, popt);

hdos = popt(5:2:end);
d7gs = popt(6:2:end);

% Account for steady state magnetization
fa = 85;
tr = 360;
t1_d7g = 75; % ms
t1_hdo = 360; %ms
sf_d7g = (1-exp(-tr/t1_d7g)) / (1-exp(-tr/t1_d7g)*cosd(fa));
sf_hdo = (1-exp(-tr/t1_hdo)) / (1-exp(-tr/t1_hdo)*cosd(fa));

% Normalize to NA spectrum
d7g_concs = d7gs./hdos(1) / sf_d7g * sf_hdo * na_conc;
hdo_concs = hdos./hdos(1) * na_conc;


%% Plotting
figure('Name','Paper Figure 2', 'Position',[881, 206, 822, 629]);
parent = tiledlayout(1,2, 'TileSpacing','tight', 'Padding','none');
fontsize = 20;

nexttile(parent,1);
set(gca, 'XTick',[]);
set(gca, 'YTick',[]);
xlabel('\delta (^2H PPM)', 'FontSize',fontsize, 'FontWeight','bold');
t1_left = tiledlayout(parent, 3,2, 'TileSpacing','tight', 'Padding','none');
for i=1:n_conc
    nexttile(t1_left);
    plot(ppm_ax,nmr_specs(i,:), 'k-', 'LineWidth',0.75);
    hold on;
    plot(ppm_ax,specs(i,:), 'k-', 'LineWidth',2);
    plot(ppm_ax,fit_specs(i,:), 'r-', 'LineWidth',1);
    hold off;
    xlim([-2,10])
    ylim([0,1]);
    ax = gca;
    ax.XDir = 'reverse';
    ax.XTick = [];
    ax.YTick = [];
    conc_anot = sprintf('%*d mM', 2,concs(i));
    text(-1.7,0.9, conc_anot,...
        'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','right');
end
nexttile(t1_left, 5);
set(gca, 'XTick',-1:2:9);
nexttile(t1_left, 6);
set(gca, 'XTick',-1:2:9);
t1_left.Layout.Tile = 1;

t1_right = tiledlayout(parent, 2,1, 'TileSpacing','tight', 'Padding','none');
nexttile(t1_right);
plot(concs, na_conc*ones(size(concs)), 'r--', 'LineWidth',1);
hold on;
plot(concs, hdo_concs, 'k.-', 'MarkerSize',20);
hold off;
ylabel('[HDO] (mM)', 'FontSize',fontsize, 'FontWeight','bold');
axis square;
ylim([0,18]);
grid on;
nexttile(t1_right);
plot(concs, concs, 'r--', 'LineWidth',1, 'DisplayName','Expected');
hold on;
plot(concs, d7g_concs, 'k.-', 'MarkerSize',20, 'DisplayName','Recovered');
hold off;
ylabel('[Glc.] (mM)', 'FontSize',fontsize, 'FontWeight','bold');
xlabel('[Glc.] (mM)', 'FontSize',fontsize, 'FontWeight','bold');
axis square;
ylim([0,18]);
grid on;
t1_right.Layout.Tile = 2;
legend('FontSize',fontsize/1.25, 'Location','northwest');




