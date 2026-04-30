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

% Measurement 1: Hi spectral resolution
data_dir = '..\Raw_Data\NMR_Conc_Exp\';  % From NMR dillution experiment 20251031
% data_dir = 'C:\Users\rboyce\OneDrive - Inside MD Anderson\Documents\Raw_Data\nmr300\20251031_remedial_HDO\';
scans = {'8','7','6','5','4','3'};
concs = [ 0,  3,  6,  9,  12, 15];  % mM -- measured
concs = concs / 5;
tr = 360; % ms
lb = 55;

% Measurement 2: Low spectral resolution
% data_dir = '..\Raw_Data\NMR_Conc_Exp_Atmpt2\';  % Redid experiment out of fear of having messed up dillution
% scans = {'8','7','6','5','4','9'};
% concs = [ 0,  3,  6,  9,  12, 15];  % mM -- measured
% tr = 1000; % ms <-- this is an underestimate
% lb = 20;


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

[~,max_loc] = max( nmr_specs(1,:) );
ppm_ax = ppm_ax - ppm_ax(max_loc) + 4.7;   % Shift HDO peak to 4.7 PPM


%% Spectral fitting
n_fits = 20;
jbopts = optimset('display','off');
guess = [4.7,10,  3.8,0.5];
lb    = [4.6,5,   3.5,0.05]; 
ub    = [4.8,200, 3.9,50];
guess = [guess(:)', 15*ones(1,n_conc*2)];
lb    = [lb(:)',      zeros(1,n_conc*2)];
ub    = [ub(:)',   999*ones(1,n_conc*2)];
bestresid = Inf; 
fprintf('Beginning spectral fitting...\n');
for i=1:n_fits
    fprintf('\t%d / %d\n', i,n_fits);
    p0 = guess*10 .* rand(size(guess));
    [fits, resid] = lsqnonlin(@(x) hdo_glc_spec(x, ppm_ax, concs, abs(specs)),...
        p0, lb, ub, jbopts);
    if resid < bestresid
        bestresid = resid;
        bestfits = fits;
    end
end
popt = bestfits;
hdos = popt(5:2:end);
d7gs = popt(6:2:end);

[fit_specs, ~,~] = hdo_glc_spec(popt, ppm_ax, concs);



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
% na_conc = 15.3; % Fitted value from Measurement #1
% na_conc = 17.2; % Assumming ocean water 0.0156% abundance (a la Bowtell, Chen)

% Normalize to NA spectrum
d7g_concs = d7gs * (na_conc/hdos(1)) * (sf_hdo/sf_d7g) / 7;
hdo_concs = hdos * (na_conc/hdos(1)); 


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


%% Demonstrate what the spectral fitting is doing
r2s = 1;
% r2s = 2.983;
beta_frac = 0;
x = [4.7,10, 3.6,1];
ampl = [1,1.5];
[~, ind_peaks] = hdo_glc_spec([x,ampl], ppm_ax, 0);

figure('Position',[200, 538, 667, 298]);
fontsize = 12;
% plot(ppm_ax, ind_peaks(1,:)*sf_d7g, 'g-');
plot(ppm_ax, abs(ind_peaks(1,:)), 'g-', 'DisplayName','Four Lorentzian Basis Shape');
hold on;
% plot(ppm_ax, ind_peaks(2,:)*sf_hdo, 'b-');
plot(ppm_ax, abs(ind_peaks(2,:)), 'b-', 'DisplayName','Single Lorentzian Shape');
hold off;
set(gca, 'XDir','reverse');
xlabel('PPM', 'FontSize',15);
xlim([0,10]);
grid on;
legend('FontSize',fontsize, 'Location','NorthWest');

d7g_auc = sum(ind_peaks(1,:));
hdo_auc = sum(ind_peaks(2,:));

% fprintf('Glc. AUC: %.2f\nHDO  AUC: %.2f\nRatio: %.2f\n', d7g_auc, hdo_auc, d7g_auc/hdo_auc);

fprintf('\nFitted [NA]: %.2f\nLinear fit R2: %.3f\n\n', na, lin_mod.Rsquared.Adjusted);
