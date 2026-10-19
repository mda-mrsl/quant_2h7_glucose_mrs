close all;
clear; 

addpath('C:\Users\rboyce\OneDrive - Inside MD Anderson\Documents\Scientific_Projects\h2_spectr_modeling\Expmts\AMARES_Prelim\OXSA');
startup;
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

% Measurement 1: Hi spectral resolution
data_dir = '..\Raw_Data\NMR_Conc_Exp\';  % From NMR dillution experiment 20251031
% data_dir = 'C:\Users\rboyce\OneDrive - Inside MD Anderson\Documents\Raw_Data\nmr300\20251031_remedial_HDO\';
scans = {'8','7','6','5','4','3'};
concs = [ 0,  3,  6,  9,  12, 15];  % mM -- measured
concs = concs / 5;
tr = 360; % ms
lb = 55;


%% Read in and transform raw data
first_method = readBrukerHeader( fullfile(data_dir,scans{1},'acqu') );
fid_size = floor(first_method.TD / 2);

n_conc = length(concs);
nmr_specs = zeros(n_conc, fid_size);
specs = zeros(n_conc, fid_size);
fids = zeros(n_conc, fid_size);
% nmr_fids = zeros(n_conc, fid_size);
n_conc = length(scans);
for i=1:n_conc
    scan_dir = scans{i};
    read_dir = fullfile( data_dir, scan_dir );
    meth = readBrukerHeader( fullfile(read_dir,'acqu') );
    raw = readBrukerFid( read_dir );
    
    fid_size = floor(meth.TD/2);
    taxis = linspace(0, meth.TE, fid_size);  % ms
    ppm_ax = linspace(-meth.SW/2, meth.SW/2, fid_size);

    dig_shift = 77;
    raw = [raw(dig_shift:end); zeros(dig_shift-1,1)];

    % Apply line broadening
    taxis = taxis / 1000;
    decay = exp( -taxis * lb * pi / 2 );
    fid = raw .* decay.';
    fids(i,:) = fid;

    nmr_spec = fftshift( fft(raw) );
    nmr_specs(i,:) = abs(nmr_spec);
    spec = fftshift( fft(fid) );
    specs(i,:) = abs(spec);
end
norm_fac = max(specs, [], 'all');
specs = specs / norm_fac;
nmr_specs = nmr_specs / max(nmr_specs, [], 'all');

[~,max_loc] = max( nmr_specs(1,:) );
dppm = ppm_ax(max_loc);
% ppm_ax = ppm_ax - ppm_ax(max_loc) + 4.7;   % Shift HDO peak to 4.7 PPM


%% Time-domain fitting -- updated with AMARES on October 12, 2026
pk = AMARES.priorKnowledge.PK_GlcMod;
parms.imagingFrequency = meth.BF1;
parms.dwellTime = 1/(meth.SW*parms.imagingFrequency);
parms.samples = fid_size;
parms.beginTime = 0; %0.044321;
parms.timeAxis = taxis.';
parms.ppmAxis = ppm_ax.';
fit_specs = zeros( n_conc,fid_size ); 
ind_specs = zeros( n_conc,2,fid_size );
for i = 1:n_conc
    
    temp_ppm = ppm_ax - 4.7; % + ppm_ax(max_loc) - 4.7;
    this_fid = fids(i,:).';

    % What are we feeding to AMARES?
    [fitResults, fitStatus, figureHandle, CRBResults] = AMARES.amaresFit(this_fid, parms, pk, 0);
    xFit = fitStatus.xFit;
    [modelFid,~,modelFids]= AMARES.makeModelFidAndJacobianReIm(fitStatus.xFit, fitStatus.constraintsCellArray,...
        parms.beginTime, parms.dwellTime, parms.imagingFrequency, parms.samples, 'complexOutput',true);

    fit_specs(i,:) = abs( fftshift(fft(modelFid)) );
    modelFids = [modelFids(:,1), sum(modelFids(:,2:end),2)];
    ind_fits = abs( fftshift(fft(modelFids,[],1),1) );
    ind_specs(i,:,:) = ind_fits.';
    
    % % Visualize the fitting
    % figure('Position',[528,389, 810, 420]); 
    % tiledlayout(1,2, 'TileSpacing','tight', 'Padding','tight');
    % nexttile;
    % % plot( real(this_fid)/max(real(this_fid)), 'r-', 'LineWidth',0.75 );
    % plot( taxis, real(this_fid)/max(real(this_fid)), 'k-', 'LineWidth',1 );
    % hold on;
    % plot( taxis, real(modelFid)/max(real(modelFid)), 'r-', 'LineWidth',0.75 );
    % xlabel('Time Domain (sec)');
    % 
    % nexttile;
    % these_specs = [modelFids(:,1), sum(modelFids(:,2:end),2)];
    % these_specs = abs( fftshift(fft(these_specs,[],1),1) );
    % this_spec = abs( fftshift(fft(this_fid)) );
    % norm_fac = max(this_spec);
    % this_spec = this_spec / norm_fac;
    % these_specs = these_specs / norm_fac;
    % plot( ppm_ax, this_spec, 'k-', 'LineWidth',0.75 );
    % hold on;
    % plot( ppm_ax, fit_specs(i,:)/norm_fac, 'r-', 'LineWidth',0.75);
    % plot( ppm_ax, these_specs(:,1)/2, 'b-', 'LineWidth',0.5 );
    % plot( ppm_ax, these_specs(:,2)/2, 'g-', 'LineWidth',0.5 );
    % xlabel('PPM Offset');
    % 
    % drawnow;

end
fit_specs = fit_specs / norm_fac;
ind_specs = ind_specs / norm_fac;
aucs = sum(ind_specs, 3);
hdos = squeeze( aucs(:,1) );
d7gs = squeeze( aucs(:,2) );


% Account for steady state magnetization
fa = 85;
t1_d7g = 75; % ms
t1_hdo = 360; %ms
sf_d7g = (1-exp(-tr/t1_d7g)) / (1-exp(-tr/t1_d7g)*cosd(fa));
sf_hdo = (1-exp(-tr/t1_hdo)) / (1-exp(-tr/t1_hdo)*cosd(fa));


%% Fit a linear model to get m, which depends on [NA]
% [Glc] = (1/7) * ([NA]/{NA}) * (SF_hdo/SF_glc) * {Glc}
% Glc_AUC = 7 * {NA} * (SF_glc/SF_hdo) * [Glc]  * (1/[NA])

x = concs * 7 * hdos(1) * (sf_d7g / sf_hdo);
y = d7gs;
lin_mod = fitlm(x,y, 'Intercept',true);
na = 1 / lin_mod.Coefficients{end,1};
inter = lin_mod.Coefficients{1,1};

figure('Name','Linear Fit for [NA]', 'Position',[471, 71, 393, 380]);
tiledlayout(1,1, 'TileSpacing','tight', 'Padding','tight');
nexttile;
fontsize = 15;
hold on;
plot(concs, d7gs,'k.-', 'LineWidth',1.25, 'MarkerSize',20, 'DisplayName','Measured');
plot(concs, (1/na)*x+inter, 'r-', 'DisplayName','Linear Fit');
hold off;
xlabel('Measured [Glc] (mM)', 'FontSize',fontsize);
ylabel('Glc Signal AUC', 'FontSize',fontsize);
legend('FontSize',fontsize, 'Location','SouthEast');
grid on;
axis square;
na_annotation = sprintf('[NA] = %.1f mM\nAbund: %.4f %%', na, na/55.5/2/10);
text(0.05,0.75,na_annotation, 'FontSize',fontsize, 'Units','normalized');

na_conc = na;
% na_conc = 13.2; % Assuming fresh water 0.0115% abundance (a la de Graaf, Brindle)
% na_conc = 14.7; % Fitted value from Measurement #1
% na_conc = 17.2; % Assumming ocean water 0.0156% abundance (a la Bowtell, Chen)

% Normalize to NA spectrum
d7g_concs = d7gs * (na_conc/hdos(1)) * (sf_hdo/sf_d7g) / 7;
% hdo_concs = hdos * (na_conc/hdos(1)); 
hdo_concs = hdos * na_conc/mean(hdos);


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
    plot(ppm_ax,abs(fit_specs(i,:)), 'r-', 'LineWidth',1);
    hold off;
    xlim([-2,10])
    ylim([0,1]);
    ax = gca;
    ax.XDir = 'reverse';
    ax.XTick = [];
    ax.YTick = [];
    % conc_anot = sprintf('%*d mM', 2, concs(i));
    conc_anot = sprintf('%.1f mM', concs(i));
    text(-1.7,0.9, conc_anot,...
        'FontSize',fontsize/1.25, 'FontWeight','bold', 'HorizontalAlignment','right');
end
nexttile(t1_left, 1);
text(0.02,0.9, 'A', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
nexttile(t1_left, 5);
set(gca, 'XTick',-1:2:9);
nexttile(t1_left, 6);
set(gca, 'XTick',-1:2:9);
t1_left.Layout.Tile = 1;

t1_right = tiledlayout(parent, 2,1, 'TileSpacing','tight', 'Padding','none');
nexttile(t1_right);
plot(concs, na_conc*ones(size(concs)), 'r--', 'LineWidth',1, 'DisplayName','Expected');
hold on;
plot(concs, hdo_concs, 'k.-', 'MarkerSize',20, 'DisplayName','Recovered');
hold off;
ylabel('Fit [HDO] (mM)', 'FontSize',fontsize, 'FontWeight','bold');
axis square;
ylim([0,25]);
grid on;
legend('FontSize',fontsize/1.25, 'Location','northeast');
text(0.02,0.9, 'B', 'FontSize',32, 'FontWeight','bold', 'Units','normalized');
nexttile(t1_right);
plot(concs, concs, 'r--', 'LineWidth',1, 'DisplayName','Expected');
hold on;
plot(concs, d7g_concs, 'k.-', 'MarkerSize',20, 'DisplayName','Recovered');
hold off;
ylabel('Fit [Glc.] (mM)', 'FontSize',fontsize, 'FontWeight','bold');
xlabel('Dilution [Glc.] (mM)', 'FontSize',fontsize, 'FontWeight','bold');
axis square;
% ylim([0,18]);
grid on;
t1_right.Layout.Tile = 2;
fit_na_anot = sprintf('Fitted C_{NA}: %.1f mM', na_conc);
text(.05,.9, fit_na_anot, 'Units','normalized', 'FontSize',fontsize*0.8)
