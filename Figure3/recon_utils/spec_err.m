function [resid] = spec_err(x, freq_ax, data, taxis)
%     [sim_data] = spec_err(x, freq_ax)  % <-- ntp is inferred from length of x 
    n_reps = 0.5*length( x(6:end) );
    n_reps = floor(n_reps);
    fid_size = length(freq_ax);

    % Data from fitting 2H7-glucose spectrum in preclinnical 7T MRI
    d7g_peak_amps = [0.19, 0.17, 0.66, 0.71];
    d7g_peak_locs = [5.24, 4.67, 3.75, 3.28];
    d7g_peak_r2ss = [1.44, 0.56, 1.03, 1.25];
    
    noise_floor = x(1);
    hdo_width   = x(2);
    hdo_center  = x(3);
    d7g_width   = x(4);
    d7g_center  = x(5);   


    % Make the HDO spectrum
    hdo_peak = zeros(1,fid_size);
    freq = 2*pi*(freq_ax - hdo_center);
    r2s = hdo_width;
    hdo_peak(1,:) = r2s ./ sqrt(freq.^2 + r2s^2);

    % Make the D7G spectrum -- same through all reps, just scale
    d7g_peak = zeros( 1,fid_size );
    for i = 1:length(d7g_peak_amps)
        r2s = d7g_peak_r2ss(i) * d7g_width;
        freq = 2*pi*(freq_ax - d7g_peak_locs(i) - d7g_center);
        
        sub_peak = r2s ./ sqrt(freq.^2 + r2s^2);
        sub_peak = d7g_peak_amps(i) * sub_peak / max(sub_peak); 
        d7g_peak = d7g_peak + sub_peak;
    end


    pred = zeros( n_reps,fid_size );
    for rep = 1:n_reps
        d7g_height = x(4 + rep*2); 
        hdo_height = x(5 + rep*2);
        hdo = hdo_height * hdo_peak / max(hdo_peak);
        d7g = d7g_height * d7g_peak / max(d7g_peak);

        fitted_signal = hdo + d7g;
        fitted_signal( fitted_signal < noise_floor ) = noise_floor;
        pred(rep, :) = fitted_signal; 
    end


    % Check if user wants the residual or the Lorentzian
    if nargin < 3
        resid = pred;
    else
        resid = pred - data;

        d7g_filter = normpdf(freq_ax, 3.6, 0.5);
        d7g_filter = d7g_filter / max(d7g_filter);
        hdo_filter = normpdf(freq_ax, 4.7, 0.3);
        hdo_filter = hdo_filter / max(hdo_filter);
        double_gauss_filter = d7g_filter + hdo_filter;  % Gaussian filter to prioritize center of spectra fits
        gauss_filter = hdo_filter;

        % gauss_filter = normpdf(freq_ax, 4.7, 0.5);
        % double_gauss_filter = normpdf(freq_ax, 4.7, 0.3) + normpdf(freq_ax, 3.7, 0.5);  % Gaussian filter to prioritize center of spectra fits
        resid(taxis < 0, :) = resid(taxis < 0, :) .* gauss_filter;
        resid(taxis >= 0,:) = resid(taxis >= 0,:) .* double_gauss_filter;
        resid = resid(:);  % <-- flatten into a pretty vector for lsqnonlin
    end
end