function [spec, ind_peaks] = shaped_spec(x, ampl, freq_ax)

%{
    October 9, 2025

For each peak, we need:
- Amplitude
- R2* factor
- Peak location

Inputs:
    - x:         vector of peak parameters with following content
                     [Noise floor, HDO FWHM, HDO loc, D7G R2* factor, D7G loc offset]
    - ampl:      2-vector with representing AUC of each curve [HDO ampl, D7G ampl]
    - freq_ax:   spectral freq. axis in PPM

Outputs:
    - spec:      the spectral shape specified by input parameters
    - ind_peaks: individual fitted peaks [HDO; D7G] 
%}

    spec_size = length(freq_ax);

    % Data from fitting 2H7-glucose spectrum in preclinnical 7T MRI
    d7g_peak_amps = [0.19, 0.17, 0.66, 0.71];
    d7g_peak_locs = [5.24, 4.67, 3.75, 3.28];
    d7g_peak_r2ss = [1.44, 0.56, 1.03, 1.25];

    noise_floor = x(1);
    hdo_width   = x(2); 
    hdo_center  = x(3);
    d7g_width   = x(4);
    d7g_center  = x(5);

    hdo_ampl = ampl(1);
    d7g_ampl = ampl(2);

    % Make the HDO spectrum
    hdo_peak = zeros(1,spec_size);
    freq = 2*pi*(freq_ax - hdo_center);
    r2s = hdo_width;
    hdo_peak(1,:) = r2s ./ sqrt(freq.^2 + r2s^2);  % Abs Lorentzian
    % hdo_peak(1,:) = r2s ./ (freq.^2+r2s^2);          % Real Lorentzian
    hdo_peak = hdo_ampl * hdo_peak / sum(hdo_peak, 'all'); 

    % Make the D7G spectrum
    d7g_peak = zeros( 1,spec_size );
    for i = 1:length(d7g_peak_amps)
        r2s = d7g_peak_r2ss(i) * d7g_width;
        freq = 2*pi*(freq_ax - d7g_peak_locs(i) - d7g_center);

        sub_peak = r2s ./ sqrt(freq.^2 + r2s^2);  % Abs Lorentzian 
        % sub_peak = r2s ./ (freq.^2 + r2s^2);  % Real Lorentzian
        sub_peak = d7g_peak_amps(i) * sub_peak / max(sub_peak);
        d7g_peak = d7g_peak + sub_peak;
    end
    d7g_peak = d7g_ampl * d7g_peak / sum(d7g_peak,'all');

    ind_peaks = [d7g_peak; hdo_peak];
    spec = hdo_peak + d7g_peak;
    spec( spec < noise_floor ) = noise_floor;

end