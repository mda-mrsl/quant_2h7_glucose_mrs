function [resid, ind_peaks] = modded_spec(fitvars, ppm_ax, taxis, data)
%{
    Objective function for spectral fitting.
    
    For a single spectrum pass a scalar to taxis.
%}

    ntp = length(taxis);
    n_pnts = length(ppm_ax);
    working_frq = 46.1005;
    hz_ax = ppm_ax * working_frq;

    % Extract variables
    hdo_loc_hz  = fitvars(1) * working_frq;
    hdo_t2s     = fitvars(2) / 1000;
    glc_off_hz  = fitvars(3) * working_frq;
    glc_t2s_mult = fitvars(4);
    hdo_r2s = 1 / hdo_t2s;

    hdo_amps = fitvars(5:2:end);
    glc_amps = fitvars(6:2:end);

    % Glucose spectrum fit values fitted on 4/28/2026
    % Increase the HDO spike by increasing Alpha anomer concentration,
 
    %          Peak 1,  Peak 2, Beta,  Alpha
    g_amps =  [0.5957, 0.8214, 0.2075, 0.2308];
    % g_amps =  [0.5957, 0.8214, 0.2075, 0.1308];                                % Normalized peak heights
    g_locs = ([-0.3530, 0.0107, 0.8708, 1.4845] * working_frq) + glc_off_hz;  % Peak frq offset in PPM
    g_t2s  = ([22.5707, 13.9687, 17.8497, 11.5463]/1000 * glc_t2s_mult);  % T2s, convert ms to s
    
    % Iterate over all time points
    g_r2s = 1./g_t2s;
    specs = zeros(ntp, n_pnts);
    ind_peaks = zeros(2, ntp, n_pnts);
    for t = 1:ntp
        % 1. HDO Peak (Single Complex Lorentzian)
        hdo_spec = 1 ./ (hdo_r2s + 1j*2*pi*(hz_ax-hdo_loc_hz));
        hdo_spec = hdo_amps(t) * hdo_spec / sum(abs(hdo_spec));

        % 2. Glucose Peaks (Vectorized across all 4 peaks)
        W = hz_ax - g_locs'; 
        g_peaks = 1 ./ (g_r2s' + 1j*2*pi*W);
        
        % Normalize glucose to enforce relative peak amplitudes
        g_peaks = g_peaks ./ max(abs(g_peaks), [], 2);
        g_sum = g_amps * g_peaks;
        
        % Final Glucose Scaling
        complex_glc = glc_amps(t) * g_sum / sum(abs(g_sum));
        
        specs(t, :) = hdo_spec + complex_glc;
        ind_peaks(:, t, :) = [complex_glc; hdo_spec];
    end

    if nargin < 4
        resid = specs;
    else
        resid = abs(specs) - abs(data);
        resid = resid(:);
    end
end