close all;
clear; 

addpath('../OXSA');
startup;
addpath('../BrukerIO');
addpath('./constr_spec_mod_e');

%{
The point: Hopefully as the linewidths get larger, AMARES has more and more
problems distinguishing these things with some noise, but if you include
kinetic information then you can do better. 
%}


% Base simulation parameters
% linewidths = [25, 50];
linewidths = [10, 20, 30, 40, 50];
n_noise = 50;
snr = 35;
fontsize = 15;
verbose = 0;
save_vars = 1;
n_fits = 1000;
n_workers = 20;

% Set up text file logging
tic;
start_time = char(datetime('now', 'Format', 'HH:mm'));
time_tag = char(datetime('now', 'Format', 'yyyMMdd_HHmmss'));
save_file = ['lineVaryResult_' time_tag '.mat'];
log_file = fopen('runlog_linewidth.txt', 'w');
fprintf(log_file, '\n\nStarting simulation at %s with following parameters...\n\tn_noise = %.0f\n\tn_fits = %.0f\n\tn_workers = %.0f\n\tn_linewidths = %.0f\n',...
    start_time, n_noise, n_fits, n_workers, length(linewidths));

% Set up parallelization
poolObj = gcp('nocreate');
if isempty(poolObj)
    parpool('local', n_workers);
else
    if poolObj.NumWorkers ~= n_workers
        delete(poolObj); 
        parpool('local', n_workers);
    end
end

% Draw out the assumed concentration kinetics
taxis = (0: 1 :59).';
taxis = taxis - 3; 
%       m     mu     kve   kg   vb
k = [  7.5,  0.01, 5/60, 3/60, 0.6 ];  % Values from typical in vivo acquisition
kinetics = dummy( k, taxis );
if verbose
    figure('Name','Assume Kinetics', 'Position',[17.8, 702.6, 560, 268.8]); 
    plot(taxis, kinetics(1,:), 'gx', 'DisplayName','[Glc]', 'LineWidth',1);
    hold on;
    plot(taxis, kinetics(2,:), 'bx', 'DisplayName','[HDO]', 'LineWidth',1.2);
    hold off;
    xlabel('Time (min)', 'FontSize',fontsize);
    ylabel('Concentration (mM)', 'FontSize',fontsize);
    xlim([taxis(1),taxis(end)]);
    grid on;
end

% Set parameters for AMARES spectral fitting and stuff
SW = 20; % ppm
fid_size = 128;
ppm_ax = linspace(-SW/2,SW/2,fid_size) + 4.7;
parms.imagingFrequency = 46.1;  % MHz
parms.dwellTime = 1/(SW*parms.imagingFrequency);
parms.samples = fid_size;
parms.beginTime = 0;
parms.timeAxis = taxis; 
parms.ppmAxis = ppm_ax;

% Loop through the linewidths -- save interesting sim results
out_true_specs = zeros(   length(linewidths),         length(taxis),fid_size );
out_noise_specs = zeros(  length(linewidths),n_noise, length(taxis),fid_size );
out_oxsa_fits = zeros(    length(linewidths),n_noise, length(taxis),fid_size );
out_oxsa_concs = zeros(   length(linewidths),n_noise, 2,length(taxis)        );
out_constr_fits = zeros(  length(linewidths),n_noise, length(taxis),fid_size );
out_constr_popts = zeros( length(linewidths),n_noise, 10 );
out_constr_concs = zeros( length(linewidths),n_noise, 2,length(taxis) );
for i=1:length(linewidths)
    
    % Synthesize noiseless spectra
    width = linewidths(i);
    sim_fids = zeros( length(taxis),fid_size );
    sim_specs = zeros( length(taxis),fid_size );
    for t=1:length(taxis)
        concs = kinetics(:,t);
        amps = concs2amps(concs, width); 
        fprintf('\n\n');
        pk = perturbed_GlcMod(amps, width, 0);
        
        [modelFid, ~] = AMARES.makeInitialValuesModelFid(pk, parms, 'sumMultiplets',true);
        modelSpec = fftshift( fft(modelFid) );
        sim_fids(t,:) = modelFid;
        sim_specs(t,:) = modelSpec;
    end
    if verbose > 1
        fig2 = figure('Name','Synthesize noiseless spectra', 'Position',[617.8, 552.2, 560, 420]);
        plot_spectra(fig2, abs(sim_specs), ppm_ax);
    end
    out_true_specs(i,:,:) = sim_specs;

    % Loop through the noise conditions
    mu = 0; 
    sigma = max(abs(sim_fids),[],'all') / snr;
    parfor j=1:n_noise

        % Add Noise to synthetic spectra
        real_noise = normrnd( mu, sigma/sqrt(2), size(sim_fids));
        imag_noise = normrnd( mu, sigma/sqrt(2), size(sim_fids));
        noise_fids = sim_fids + real_noise + 1j*imag_noise;
        noise_specs = fftshift( fft(noise_fids,[],2),2 );
        out_noise_specs(i,j, :,:) = noise_specs;
        if verbose > 2
            fig3 = figure('Name','Add noise to spectra', 'Position',[1208.2, 554.6, 560, 420]);
            plot_spectra(fig3, abs(noise_specs), ppm_ax);
        end

        % Fit an AMARES model to the simulated data
        oxsa_fits = zeros( length(taxis),fid_size );
        oxsa_amps = zeros( length(taxis),2 );
        oxsa_concs = zeros( length(taxis),2 );
        for t=1:length(taxis)
            [fitResults, fitStatus, figureHandle, CRBResults] = AMARES.amaresFit(noise_fids(t,:).', parms, pk, 0, 'quiet',true);
            xFit = fitStatus.xFit;
            [modelFid,~,~]= AMARES.makeModelFidAndJacobianReIm(fitStatus.xFit, fitStatus.constraintsCellArray,...
                parms.beginTime, parms.dwellTime, parms.imagingFrequency, parms.samples, 'complexOutput',true, 'sumMultiplets',true);
            oxsa_fits(t,:) = modelFid;
            oxsa_amps(t,:) = [fitResults.amplitude(3), fitResults.amplitude(1)];  % Only the 2nd entry in the multiplet has ampl factor of 1
            oxsa_concs(t,:) = amps2concs(oxsa_amps(t,:), oxsa_amps(1,2));
        end
        oxsa_specs = fftshift( fft(oxsa_fits,[],2),2 );
        oxsa_concs = oxsa_concs';
        if verbose > 2
            fig4 = figure('Name','Fit OXSA to the spectra', 'Position',[26.6, 49.8, 560, 419.2]);
            plot_spectra(fig4, abs(noise_specs), ppm_ax, abs(oxsa_specs));
        end
        out_oxsa_fits(i,j, :,:) = oxsa_fits; 
        out_oxsa_concs(i,j, :,:) = oxsa_concs;

        % Fit constrained spectral kinetic model to simulated data
        t_inj = 0.5;
        [~,constr_specs, constr_kinetics,~,~, constr_popt,constr_popt_key] = ...
            constr_recon_dummy(noise_specs, taxis, ppm_ax, 0, t_inj, n_fits);
        if verbose > 2
            fig5 = figure('Name','Perform spectral-kinetic fitting', 'Position',[617.8, 49.8, 560, 419.2]);
            plot_spectra(fig5, abs(noise_specs), ppm_ax, abs(constr_specs))
        end
        out_constr_fits(i,j, :,:) = constr_specs;
        out_constr_popts(i,j, :) = constr_popt;
        out_constr_concs(i,j, :,:) = constr_kinetics;

        if verbose > 2
            figure('Name','Compare kinetic curves', 'Position',[1229, 141, 560, 268.8]);
            scatter(taxis, kinetics(1,:), 'gx', 'MarkerEdgeAlpha',0.5);
            hold on;
            sim_data = scatter(taxis, kinetics(2,:), 'bx', 'MarkerEdgeAlpha',0.5, 'DisplayName','Assumed');
            plot( taxis, constr_kinetics(1,:), 'g--', 'LineWidth',1.9 );
            constr_kin = plot( taxis, constr_kinetics(2,:), 'b--', 'LineWidth',2, 'DisplayName','Spec-Kin Recon');
            plot( taxis, oxsa_concs(1,:), 'g-', 'LineWidth',1.9 );
            oxsa_kin = plot( taxis, oxsa_concs(2,:), 'b-', 'LineWidth',2, 'DisplayName','OXSA Recon' );
            hold off;
            xlabel('Time (min)', 'FontSize',fontsize);
            ylabel('Concentration (mM)', 'FontSize',fontsize);
            grid on;
            xlim([taxis(1),taxis(end)]);
            legend([sim_data; constr_kin; oxsa_kin], 'FontSize',fontsize/1.25, 'Location','northwest');
        end
    end

    cur_time = toc; 
    fprintf(log_file, '\tFinished linewidth # %d / %d after %.0f min or %.2f hrs\n',...
        i,length(linewidths), cur_time/60, cur_time/60/60);

end

save(save_file,...
    'taxis','kinetics','linewidths','n_noise','snr',...
    'out_true_specs','out_noise_specs',...
    'out_oxsa_fits','out_oxsa_concs',...
    'out_constr_fits','out_constr_popts','out_constr_concs');

total_time = toc; 
fprintf(log_file, 'Successfully saved data.\nTotal runtime: %.0f min or %.2f hrs\n',...
    total_time/60, total_time/60/60);
fclose(log_file);
