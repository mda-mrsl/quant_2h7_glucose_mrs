function [resid, conc_curves] = spec_dummy_obj(x, taxis, freq_ax, acqp, t_inj, specs)
%{
    October 15, 2025

The objective function for the constrained spectral reconstruction. This
can either be used inside lsqnonlin to optimize, or be called explicitly to
give a predicted time series of spectra.

Dependencies:
    - single_spec.m
    - sp3.m

Inputs: 
    - x:            vector of parameters that need to be fit
       Spectral parameters -- [Noise Floor, HDO FWHM, HDO loc, D7G R2* factor, D7G loc offset,
        Kinetic parameters --  m, mu, kve, kglyc, vb]
    - taxis:        vector of time points in minutes for each spectrum
    - freq_ax:      vector of freq. bins in PPM with HDO at 4.7
    - acqp:         vector of acquisition parameters [Repetition Time (ms), Flip Angle (degrees)]
    - (OPT) specs:  observed data with shape [length(taxis), length(freq_ax)]
Outputs: 
    - fit_specs:    the series of spectra obeying kinetics and spectra
    - (OPT) resid:  the difference between the predicted spectra and the provided data
%}

    noise_floor = 0;
    na_conc = 12.2;

    na_auc      = x(1);  % Peak AUC for HDO
    hdo_t2      = x(2); 
    hdo_loc     = x(3);
    d7g_t2      = x(4);
    d7g_loc     = x(5);
    phi = [noise_floor, hdo_t2,hdo_loc, d7g_t2,d7g_loc];

    % if nargin < 4
    %     tr = 209; % ms (standard for WMIC data)
    %     fa = 51;  % deg
    %     t_inj = 0.45;
    % elseif nargin < 5
    %     tr = acqp(1);
    %     fa = acqp(2);
    %     t_inj = 0.45;
    % else
    %     tr = acqp(1);
    %     fa = acqp(2);
    % end
    % % t1_hdo = 250; % ms -- See experiment from 10/12
    % % t1_d7g = 60;  % ms -- See experiment from 10/12
    % % sf_hdo = (1-exp(-tr/t1_hdo)) / (1-exp(-tr/t1_hdo)*cosd(fa));
    % % sf_d7g = (1-exp(-tr/t1_d7g)) / (1-exp(-tr/t1_d7g)*cosd(fa));

    theta = x(6:end);  % Set of PK parameters
    conc_curves = dummy(theta, taxis, t_inj);

    % Correct concentration curves for RF saturation and 2H labeling
    % auc_curves = zeros(size(conc_curves));
    % auc_curves(2,:) = conc_curves(2,:) .* (na_auc/na_conc);
    % auc_curves(1,:) = conc_curves(1,:) .* (na_auc/na_conc) .* (sf_d7g/sf_hdo) * 7;

    fit_specs = zeros( length(taxis),length(freq_ax) );
    for t = 1:length(taxis)
        %                HDO AUC           D7G AUC 
        % ampl = [ auc_curves(2,t)+na_auc, auc_curves(1,t) ]; 
        ampl = [ conc_curves(2,t)+na_auc, conc_curves(1,t) ];
        % fit_specs(t,:) = single_spec(phi, ampl, freq_ax);
        fit_specs(t,:) = shaped_spec(phi, ampl, freq_ax);
    end

    if nargin < 6
        resid = fit_specs;
    else
        resid = fit_specs - specs;
        d7g_filter = normpdf(freq_ax, 3.6, 0.5);
        d7g_filter = d7g_filter / max(d7g_filter);
        hdo_filter = normpdf(freq_ax, 4.7, 0.3);
        hdo_filter = hdo_filter / max(hdo_filter);
        double_gauss_filter = d7g_filter + hdo_filter; 
        resid = resid .* double_gauss_filter;
        resid = resid(:);
    end

end