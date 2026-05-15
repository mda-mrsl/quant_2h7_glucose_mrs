function [specs, fit_specs, conc_curves, taxis, ppm_ax, popt, popt_key] = constr_recon_mod_d(data_dir, n_avgs, lb, verbose, t_inj, n_fits)

%{
    October 20, 2025

Inputs:
    - data_dir:         Full path to Bruker scan directory containing MRS experiment
    - n_avgs:           How many repetitions to include in each bin for averaging
    - lb:               Line broadening to apply in Hz
    - verbose:          0 for no output. 1 for pk_curves and fitted spectra. 2 for extra debugging figures
    - t_inj             Defaults to 30s unless specified. How long was the infusion?

Output: 
    - specs:            The reconstructed time series of spectra
    - fit_specs:        The fitted time series of spectra from constrained fitting
    - conc_curves:      The fitted concentrations (mM) from each metabolite as a function of time
    - taxis:            The left side of each time bin for the data points
    - ppm_ax:           The chemical shift offset (PPM) for the spectra
    - popt:             Fitted constrained spectral reconstruction
    - popt_key:         Column string vector representing the fitted parameters (popt)
%}

    % Handle inputs
    switch nargin
        case 0
            start_dir = 'C:\Users\rboyce\OneDrive - Inside MD Anderson\Documents\Raw_Data\bruker7t\';
            data_dir = uigetdir(start_dir, 'Select Bruker scan directory for reconstruction.');
            n_avgs = 300;
            lb = 15; 
            verbose = 1;
            t_inj = 0.5;
            n_fits = 20;
        case 1
            n_avgs = 300;
            lb = 15;
            verbose = 1;
            t_inj = 0.5;
            n_fits = 20;
        case 2
            lb = 15;
            verbose = 1;
            t_inj = 0.5;
            n_fits = 20;
        case 3
            verbose = 1;
            t_inj = 0.5;
            n_fits = 20;
        case 4
            t_inj = 0.5;
            n_fits = 20;
        case 5
            n_fits = 20;
    end
    if verbose
        fprintf('Running analysis with %davgs, %dHz lb, %.2fmin infusion time, %d fit repeats\n',...
            n_avgs, lb, t_inj, n_fits);
    end
    
    % Read in acquisition parameters from Bruker header file
    meth = readBrukerHeader( fullfile(data_dir,'method') );
    n_reps = meth.PVM_NRepetitions;
    tr = meth.PVM_RepetitionTime;  % in ms
    n_pnts = meth.PVM_SpecMatrix;
    sw = meth.PVM_SpecSW;
    ppm_ax = linspace(-sw/2, sw/2, n_pnts);
    pulse1 = meth.ExcPulse1;
    pulse1 = strrep(pulse1, '(','');
    pulse1 = strrep(pulse1, ')','');
    pulse1 = strsplit(pulse1, ',');
    fa = str2double( pulse1{3} );  % in degrees
    
    % Read raw data into FIDs and remove Bruker digital filter
    f = fopen( fullfile(data_dir,'fid'), 'r' );
    raw = fread(f, inf, 'int32');
    raw = raw(1:2:end) + 1i*raw(2:2:end);
    fclose(f);
    fids = reshape(raw, [n_pnts,n_reps]); 
    fids = [fids(meth.PVM_DigShift+1:end,:) ; zeros(meth.PVM_DigShift,n_reps)];
    
    % Bin FIDs and average over time bins
    ntp = floor( n_reps / n_avgs );
    binned = reshape(fids, n_pnts, n_avgs, ntp);
    avgd = squeeze( mean(binned, 2) );
    
    if verbose > 1
        figure('Name','First time point', 'Position',[273,211,560,420]);
        test = 50;
        plot(real(avgd(:,test)), 'k-', 'LineWidth',.75);
        hold on;
        plot(imag(avgd(:,test)), 'r-', 'LineWidth',.75);
        plot(abs(avgd(:,test)), 'k-', 'LineWidth',1.5);
        hold off; 
    end
    
    % Apply line broadening
    tacq = linspace(0, meth.PVM_DigDur, n_pnts) / 1000; % ADC time in seconds
    avgd = avgd .* exp(-tacq * pi/2 * lb)';
    
    % Fourier transform
    specs = fft(avgd, [], 1);
    specs = fftshift(specs, 1);
    
    if verbose > 1
        figure('Name','First time point', 'Position',[851,210,560,420]);
        plot(real(specs(:,test)), 'k-', 'LineWidth',.75);
        hold on;
        plot(imag(specs(:,test)), 'r-', 'LineWidth',.75);
        plot(abs(specs(:,test)), 'k-', 'LineWidth',1.5);
        hold off; 
    end
    
    specs = specs';
    if verbose > 1
        fig = figure('Name','Plot sample spectra'); 
        plot_spectra(fig, abs(specs), ppm_ax);
    end
    
    % Set time and PPM axes to proper reference values
    taxis = 0:ntp-1;
    taxis = taxis * (tr*n_avgs)/1000/60; % Experiment time in minutes
    taxis = taxis - 3; % Set injection time at t=0
    [~,hdo_loc] = max( abs(specs(1,:)) );
    ppm_ax = ppm_ax - ppm_ax(hdo_loc) + 4.7;
    
    
    %% Run through constrained kinetic-spectral fitting
    specs = abs(specs) / max(abs(specs), [], 'all');
    acqp = [tr, fa];
    
    phi = {'NA-HDO_Conc.'; 'HDO-Loc';'HDO-T2s'; 'D7G-Loc-Offset';'D7G-T2s-Fac'};
    phi_guess = [  0, 4.7,5,   3.8,0.3   ];
    phi_lb    = [  0, 4.6,1,   3.5,0.05 ];
    phi_ub    = [100, 4.9,200, 3.9,50  ];
    
    % theta = {'Ampl.';'Mu';'kve';'kglyc';'vb';'kt';'km'};
    % theta_guess = [ 3, 0.01,0.001,0.01,0.01, 5.5,   4 ];
    % theta_lb    = [ 1, 0,  0,     0,    0,    0,    0];
    % theta_ub    =[Inf, Inf, Inf, Inf,  0.1,  Inf,  Inf]; 
     
    theta = {'Ampl.';'Mu';'kve';'kglyc';'vb'};
    theta_guess = [ 3, 0.01,0.001,0.01,0.01];
    theta_lb    = [ .1, 0,  0,     0,    0  ];
    theta_ub    =[Inf, Inf, Inf, Inf,   1 ]; 

    jbopts = optimset('display', 'off');
    guess = [phi_guess, theta_guess];
    lb    = [phi_lb, theta_lb];
    ub    = [phi_ub, theta_ub];
    
    % bestresid = Inf;
    % for i=1:n_fits
    %     p0 = guess * 10 .* rand(size(guess));
    %     [fits, resid] = lsqnonlin(@(x) spec_mod_d_obj(x, taxis, ppm_ax, acqp, t_inj, specs),...
    %         p0, lb, ub, jbopts);
    %     if resid < bestresid
    %         bestresid = resid;
    %         popt = fits;
    %     end
    % end

    all_fits = cell(n_fits,1);
    all_resids = zeros(n_fits,1);
    parfor i=1:n_fits
        p0_local = guess * 10 .* rand(size(guess));
        [fits, resid] = lsqnonlin(@(x) spec_mod_d_obj(x, taxis, ppm_ax, acqp, t_inj, specs),...
            p0_local, lb, ub, jbopts);
        all_fits{i} = fits;
        all_resids(i) = resid;
    end
    [~,idx] = min(all_resids);
    popt = all_fits{idx};

    [fit_specs, conc_curves] = spec_mod_d_obj(popt, taxis, ppm_ax, acqp, t_inj);
    
    if verbose
        fig = figure('Name','Sample Spectral Fit', 'Position',[764,69,751,665]); 
        plot_spectra(fig, specs, ppm_ax, abs(fit_specs));
        
        figure('Name','Sample Kinetic Fits', 'Position',[165,289,560,251]);
        fontsize = 20;
        fit_line = 1.25;
        plot(taxis, conc_curves(1,:), 'g-', 'LineWidth',fit_line);
        hold on; 
        plot(taxis, conc_curves(2,:), 'b-', 'LineWidth',fit_line);
        hold off; 
        xlabel('Time (min)', 'FontSize',fontsize);
        ylabel('Conc. (mM)', 'FontSize',fontsize);
        grid on;
        xlim([taxis(1), taxis(end)]);
        
        fprintf('Kve = %.5f\nKglyc = %.5f\n', popt(8), popt(9));
    end

    popt_key = [phi; theta];

end
