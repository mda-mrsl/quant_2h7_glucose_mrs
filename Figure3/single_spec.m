function [spec, ind_peaks] = single_spec(x, ampl, freq_ax)

%{
    October 9, 2025
Updated December 12, 2025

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

    noise_floor = x(1);
    hdo_width   = x(2); 
    hdo_center  = x(3);
    d7g_anomer  = x(4);
    d7g_center  = x(5);

    hdo_ampl = ampl(1);
    d7g_ampl = ampl(2);

    % Make the HDO spectrum
    hdo_peak = zeros(1,spec_size);
    freq = 2*pi*(freq_ax - hdo_center);
    r2s = hdo_width;
    hdo_peak(1,:) = r2s ./ sqrt(freq.^2 + r2s^2);  % Abs Lorentzian
    % hdo_peak(1,:) = r2s ./ (freq.^2+r2s^2);          % Real Lorentzian
    hdo_peak = hdo_ampl * hdo_peak / sum(hdo_peak); 

    % Make the D7G spectrum
    gluc_parms = [noise_floor, r2s, d7g_center, d7g_anomer, d7g_ampl];
    d7g_peak = gluc_spec(gluc_parms, freq_ax)';

    ind_peaks = [d7g_peak; hdo_peak];
    spec = hdo_peak + d7g_peak;
    spec( spec < noise_floor ) = noise_floor;

end