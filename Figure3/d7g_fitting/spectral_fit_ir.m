close all;
clear;
clc; 

%{
    October 13, 2025
%}

data_dir = 'C:\Users\rboyce\OneDrive - Inside MD Anderson\Documents\Raw_Data\bruker7t\20251012_112600_mice_2h_rtb_1_27\';

% scan = '31\';
% n_avgs = 40;

scan = '30\';
n_avgs = 15;

verbose = 0;
preview = 1;
lb = 15; 
man_phase = 0;
peak_width = 0;


%% User parameters
meth = readBrukerHeader( fullfile(data_dir, scan, 'method') );
raw = readBrukerFid( fullfile(data_dir, scan) ); 

n_exp = meth.MDA_NExperiments;
n_tau = meth.MDA_NData;
fid_size = meth.PVM_DigNp;
taus = meth.MDA_Taus; 
taus = taus + 0.001;
t_per_exp = sum(taus + meth.PVM_RepetitionTime/1000); % in sec


%% Sort raw ADC output into meaningful data
% Reshape raw data in numpy order
fids = permute( reshape(raw, [fid_size*2, n_tau, n_exp]), [3, 2, 1] ); 

% Trim to fid_size (already handled above) - kept for clarity
fids = fids(:,:,1:fid_size);

% Digital shift correction (PVM_DigShift is assumed integer >=0)
fids = cat(3, fids(:,:,meth.PVM_DigShift+1:end), zeros(n_exp, n_tau, meth.PVM_DigShift) );

% Verify averaging groups
assert(mod(n_exp, n_avgs) == 0, sprintf('%d experiments cannot be averaged in groups of %d', n_exp, n_avgs));

% Average in groups of n_avgs
fids = reshape(fids, [n_avgs, n_exp/n_avgs, n_tau, fid_size]);
fids = squeeze( mean(fids, 1) );                                

% Phase correction algorithm
obj = @(phi) sum( abs( imag( squeeze(fids(end,1:3,:)) .* exp(-1i*phi) ) ), 'all' );
phase = fminbnd(obj, -pi/3, pi/3);
fids = fids .* exp( -1i*(phase + man_phase) );

% Apply line broadening
taxis = linspace(0, meth.PVM_DigDur, meth.PVM_DigNp);  % ms
taxis = taxis / 1000;  % s
decay = exp( -taxis * lb * pi / 2 );   % length = fid_size
% fids = fids .* reshape(decay, [1, 1, numel(decay)]);  % broadcast over first dims
fids = fids .* decay;

%%%% Optional: plot FIDs %%%%
if verbose
    temp = fids';
    figure('Position',[37, 570, 1800, 300]);
    plot( real( squeeze(temp(:)) ), 'k' );    % flatten like python .flatten()
    hold on;
    plot( imag( squeeze(temp(:)) ), 'r', 'LineWidth', 0.65 );
    title('Inv. Recov. FIDs', 'FontSize', 15);
    hold off;
end

% Fourier transform the FIDs
last_dim = size(fids);
last_dim = length(last_dim);
specs = fft( fids, [], last_dim);
specs = fftshift( specs, last_dim );
specs = specs / max( abs(specs),[],'all' );

%%%% Optional: plot spectra %%%%
if verbose
    temp = specs';
    figure('Position',[35, 180, 1800, 300]);
    plot( real( squeeze(temp(:)) ), 'k' );
    hold on;
    plot( imag( squeeze(temp(:)) ), 'r', 'LineWidth', 0.65 );
    title('Inv. Recov. Spectra', 'FontSize', 15);
    hold off;
end


%% Constrained IR-Spectral fitting
n_fits = 250;
[~, fid_size] = size(specs); 
freq_ax = linspace(-meth.PVM_SpecSW/2, meth.PVM_SpecSW/2, fid_size);
[~,max_loc] = max(specs(end,:));
freq_ax = freq_ax - freq_ax(max_loc) + 4.7;

jbopts = optimset('display','off');
guess = [  .9,250,1.5,4.7,.6, .9,50,1.0,  0,.6 ];
lb    = [   1,100,.75,4.5,.1,  1,10,.80,-.5,.1 ];
ub    = [ 999,500,2.7,4.9, 2, 99,99,2.5, .5, 2 ];

bestresid = Inf;
for i=1:n_fits
    p0 = guess*10 .* rand( size(guess) );
    [fits,resid] = lsqnonlin(@(x) spec_ir_obj(0,freq_ax,taus*1000, x, abs(specs) ),...
        p0, lb, ub, jbopts);
    if resid < bestresid
        bestresid = resid;
        bestfits = fits;
    end
end
popt = bestfits;
fit_specs = spec_ir_obj(0,freq_ax,taus*1000, popt);

fig = figure('Name','Demo constrained spectral fits', 'Position',[294, 469, 560, 420]);
plot_spectra(fig, abs(specs), freq_ax, fit_specs);


%% Showing inversion recovery curves
Hm   = popt(1);
Ht1  = popt(2);
Ht2  = popt(3);
Hloc = popt(4);
Heta = popt(5);

Gm   = popt(6);
Gt1  = popt(7);
Gt2  = popt(8);
Gloc = popt(9);
Geta = popt(10);

hdo_ir = Hm * (1-Heta*exp(-taus*1000/Ht1));
hdo_ir = hdo_ir / max(hdo_ir);
d7g_ir = Gm * (1-Geta*exp(-taus*1000/Gt1));
d7g_ir = d7g_ir / max(d7g_ir);

figure('Name','Display Fitted IR', 'Position',[64, 108, 785, 252]);
fontsize = 15;
tiledlayout(1,2, 'TileSpacing','compact', 'Padding','none');
% 
nexttile;
plot(taus*1000, hdo_ir, 'b-', 'LineWidth',1.5);
xlabel('Inversion Time (ms)', 'FontSize',fontsize);
ylim([-1,1.1]);
title('HDO Peak', 'FontSize',fontsize);
grid on; 
%
nexttile;
plot(taus*1000, d7g_ir, 'g-', 'LineWidth',1.5);
xlabel('Inversion Time (ms)', 'FontSize',fontsize)
ylim([-1,1.1]);
title('^2H_7-glucose Peak', 'FontSize',fontsize);
grid on;

% %% Vanilla Spectral Fitting
% n_fits = 10;
% [n_spec, fid_size] = size(specs); 
% freq_ax = linspace(-meth.PVM_SpecSW/2, meth.PVM_SpecSW/2, fid_size);
% [~,max_loc] = max(specs(end,:));
% freq_ax = freq_ax - freq_ax(max_loc) + 4.7;
% 
% jbopts = optimset('display','off');
% guess = [ 1.5,4.7,   1, 0 ];
% lb    = [ .75,4.5,  .8,-.5];
% ub    = [ 2.5,4.9, 1.9, .5];
% 
% guess = [guess(:)', .5*ones(1,n_spec*2)];
% lb    = [lb(:)',      zeros(1,n_spec*2)];
% ub    = [ub(:)',    75*ones(1,n_spec*2)]; 
% 
% bestresid = Inf;
% for i=1:n_fits
%     p0 = guess*10 .* rand( size(guess) );
%     [fits,resid] = lsqnonlin(@(x) spec_obj(0,freq_ax,taus, x, abs(specs) ),...
%         p0, lb, ub, jbopts);
%     if resid < bestresid
%         bestresid = resid;
%         bestfits2 = fits;
%     end
% end
% popt2 = bestfits2;
% fit_specs = spec_obj(0,freq_ax,taus, popt2);
% 
% fig = figure('Name','Demo vanilla spectral fits', 'Position',[886, 470, 560, 420]);
% plot_spectra(fig, abs(specs), freq_ax, fit_specs);
% 
% 
% %% Fitting the inversion recovery curves 
% hdo_ir = popt2(5:2:end);
% hdo_ir = hdo_ir / max(hdo_ir);
% d7g_ir = popt2(6:2:end);
% d7g_ir = d7g_ir / max(d7g_ir);
% 
% [hdo_t1, hdo_curve] = fit_abs_ir(taus*1000, hdo_ir);
% [d7g_t1, d7g_curve] = fit_abs_ir(taus*1000, d7g_ir);
% 
% figure('Name','Abs Inversion Recovery Curves', 'Position',[64, 108, 785, 252]);
% fontsize = 15;
% tiledlayout(1,2, 'TileSpacing','compact', 'Padding','none');
% % 
% nexttile;
% plot(taus*1000, hdo_ir, 'k.', 'MarkerSize',20);
% hold on; 
% plot(taus*1000, abs(hdo_curve), 'b-', 'LineWidth',1.5);
% xlabel('Inversion Time (ms)', 'FontSize',fontsize);
% ylim([-0.05,1.1]);
% grid on; 
% %
% nexttile;
% plot(taus*1000, d7g_ir, 'k.', 'MarkerSize',20);
% hold on;
% plot(taus*1000, abs(d7g_curve), 'g-', 'LineWidth',1.5);
% xlabel('Inversion Time (ms)', 'FontSize',fontsize)
% ylim([-0.05,1.1]);
% grid on;
% 
% 
% %% Plot results using fits to flip negative values
% hdo_ir( hdo_curve<0 ) = hdo_ir( hdo_curve<0 )*-1;
% d7g_ir( d7g_curve<0 ) = d7g_ir( d7g_curve<0 )*-1;
% 
% figure('Name','Inversion Recovery Curves', 'Position',[72, 607, 785, 305]);
% fontsize = 15;
% tiledlayout(1,2, 'TileSpacing','compact', 'Padding','none');
% % 
% nexttile;
% plot(taus*1000, hdo_ir, 'k.', 'MarkerSize',20);
% hold on; 
% plot(taus*1000, hdo_curve, 'b-', 'LineWidth',1.5);
% xlabel('Inversion Time (ms)', 'FontSize',fontsize);
% ylim([-1,1.1]);
% grid on; 
% title('HDO Peak', 'FontSize',fontsize);
% 
% nexttile;
% plot(taus*1000, d7g_ir, 'k.', 'MarkerSize',20);
% hold on;
% plot(taus*1000, d7g_curve, 'g-', 'LineWidth',1.5);
% xlabel('Inversion Time (ms)', 'FontSize',fontsize)
% ylim([-1,1.1]);
% grid on;
% title('^2H_7-glucose Peak', 'FontSize',fontsize);
% 
% 
% %% Local fitting functions for inversion recovery
% function [popt, ir_curve] = fit_abs_ir(taus, data)
%     n_fits = 10;
%     jbopts = optimset('display','off');
%     %         T1, M0, b
%     guess = [ 150, 1, 0 ];
%     lb    = [  10,0.2,0 ];
%     ub    = [ 500,1.2,1 ];
% 
%     bestresid = Inf;
%     for i=1:n_fits
%         p0 = guess*10 .* rand( size(guess) );
%         [fits,resid] = lsqnonlin(@(x) ir_exp(x, taus, data),...
%             p0, lb, ub, jbopts);
%         if resid < bestresid
%             bestresid = resid;
%             bestfits = fits;
%         end
%     end
%     popt = bestfits;
% 
%     ir_curve = ir_exp(popt, taus);
% end
% 
% function [resid] = ir_exp(vec, taus, data)
%     t1  = vec(1);
%     m0  = vec(2);
%     b   = vec(3);
%     ir_curve = m0*(1-2*exp(-taus/t1)) + b;
% 
%     if nargin < 3
%         resid = ir_curve;
%     else
%         resid = data - abs(ir_curve);
%     end
% end
