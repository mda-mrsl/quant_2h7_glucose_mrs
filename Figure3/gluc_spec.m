function [spec, anomers, ind_peaks] = gluc_spec(x, freq_ax)

%{
    October 9, 2025

For each peak, we need:
- Amplitude
- R2* factor
- Peak location

Inputs:
    - x:         vector of peak parameters with following content
                     [Noise floor, r2s, glob_off]
    - ampl:      2-vector with representing AUC of each curve [HDO ampl, D7G ampl]
    - freq_ax:   spectral freq. axis in PPM

Outputs:
    - spec:      the spectral shape specified by input parameters
    - anomers:   individual alpha and beta anomers of glucose
    - ind_peaks: individual peaks for each deuteron (14 total)
%}

    % Data from fitting 2H7-glucose spectrum in preclinnical 7T MRI
    noise_floor = x(1);
    r2s         = x(2); 
    glob_off    = x(3);
    beta_frac   = x(4);
    ampl        = x(5);
    
    alph_shifts = [5.216, 3.519, 3.698, 3.395, 3.822, 3.826, 3.749];
    beta_shifts = [4.630, 3.230, 3.473, 3.387, 3.450, 3.882, 3.707];

    alpha = zeros( length(alph_shifts),length(freq_ax) );
    
    for i=1:length(alph_shifts)
        frq = 2*pi*(freq_ax - alph_shifts(i) + glob_off);
        this_spec = r2s ./ sqrt(frq.^2 + r2s^2);  % Abs Lorentzian
        alpha(i,:) = this_spec;
    end

    beta = zeros( length(alph_shifts),length(freq_ax) );
    for i=1:length(beta_shifts)
        frq = 2*pi*(freq_ax - beta_shifts(i) + glob_off);
        this_spec = r2s ./ sqrt(frq.^2 + r2s^2);  % Abs Lorentzian equation
        beta(i,:) = this_spec;
    end


    beta = beta*beta_frac;
    alpha = alpha*(1-beta_frac);

    ind_peaks = [alpha;beta];
    anomers = [sum(alpha,1); sum(beta,1)];
    
    spec = sum( anomers,1 );
    norm_fac = sum(spec,'all');
    spec = ampl * spec / norm_fac;
    anomers = ampl * anomers / norm_fac;
    ind_peaks = ampl * ind_peaks / norm_fac;

    spec( spec < noise_floor ) = noise_floor;
    spec = spec';
end