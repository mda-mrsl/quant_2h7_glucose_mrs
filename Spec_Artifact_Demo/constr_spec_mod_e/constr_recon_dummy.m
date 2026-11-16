function [specs, fit_specs, conc_curves, taxis, ppm_ax, popt, popt_key] = constr_recon_dummy(specs, taxis, ppm_ax, verbose, t_inj, n_fits)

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

    
    if verbose > 1
        figure('Name','First time point', 'Position',[851,210,560,420]);
        plot(real(specs(:,test)), 'k-', 'LineWidth',.75);
        hold on;
        plot(imag(specs(:,test)), 'r-', 'LineWidth',.75);
        plot(abs(specs(:,test)), 'k-', 'LineWidth',1.5);
        hold off; 

        fig = figure('Name','Plot sample spectra'); 
        plot_spectra(fig, abs(specs), ppm_ax);
    end

    
    %% Run through constrained kinetic-spectral fitting
    % specs = abs(specs) / max(abs(specs), [], 'all');
    sf_hdo = 0.78;
    
    phi = {'NA-HDO_Conc.'; 'HDO-Loc';'HDO-T2s'; 'D7G-Loc-Offset';'D7G-T2s-Fac'};
    phi_guess = [  0, 4.7,5,   3.8,0.3   ];
    phi_lb    = [  0, 4.6,1,   3.5,0.05 ];
    phi_ub    = [Inf, 4.9,200, 3.9,50  ];
    
    theta     = {'Ampl.';'Mu'; 'kve';'kglyc';'vb'};
    theta_guess = [ 50, 0.01,   0.1,  0.01, 0.01];
    theta_lb    = [  0, 0.001, 0.001,  0.01,  0.001];
    theta_ub    = [Inf, 10,    0.2,    1,    1]; 

    jbopts = optimset('display', 'off');
    guess = [phi_guess, theta_guess];
    lb    = [phi_lb, theta_lb];
    ub    = [phi_ub, theta_ub];
    
    bestresid = Inf;
    for i=1:n_fits
        p0 = guess * 10 .* rand(size(guess));
        [fits, resid] = lsqnonlin(@(x) spec_dummy_obj(x, taxis, ppm_ax, sf_hdo, t_inj, specs),...
            p0, lb, ub, jbopts);
        if resid < bestresid
            bestresid = resid;
            popt = fits;
        end
    end
    [fit_specs, conc_curves] = spec_dummy_obj(popt, taxis, ppm_ax, sf_hdo, t_inj);
    
    if verbose > 1
        fig = figure('Name','Sample Spectral Fit', 'Position',[764,69,751,665]); 
        plot_spectra(fig, abs(specs), ppm_ax, abs(fit_specs));
        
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
    end

    popt_key = [phi; theta];

end