function [resid, ind_peaks, gluc_peaks] = hdo_glc_spec(fitvars, ppm_ax, taxis, data)
%{
    Wrapper to call hdo_glc_spec in a way that you can constrain all the
    spectral shapes to be the same.

    For a single spectrum pass a scalar to taxis.
%}
    
    ntp = length(taxis);
    n_pnts = length(ppm_ax);
    hdo_loc = fitvars(1);
    hdo_t2s = fitvars(2);
    glc_off = fitvars(3);
    glc_t2s = fitvars(4);

    hdo_amps = fitvars(5:2:end);
    glc_amps = fitvars(6:2:end);
    
    specs = zeros(ntp, n_pnts);
    ind_peaks = zeros(ntp, 2, n_pnts);
    gluc_peaks = zeros(ntp, 4, n_pnts);
    for t=1:ntp
        cur_parms = [hdo_amps(t),hdo_loc,hdo_t2s,  glc_amps(t),glc_off,glc_t2s];
        [this_spec, ind, gluc] = single_spec( cur_parms, ppm_ax );
        specs(t,:) = this_spec;
        ind_peaks(t, :,:) = ind;
        gluc_peaks(t, :,:) = gluc;
    end

    if nargin < 4
        resid = squeeze( specs );
    else
        resid = abs(specs) - abs(data);
        resid = resid(:);
    end

    % Get rid of the time dimension if user only wants one spectrum
    ind_peaks = squeeze(ind_peaks);
    gluc_peaks = squeeze(ind_peaks);

end


function [resid, ind_peaks, gluc_peaks] = single_spec(fitvars, ppm_ax, data)
%{
April 30, 2026

Complex model of HDO and glucose using four peaks for Glc and one for HDO

fitvars(1:3) = HDO amplitude, frq offset, T2s
fitvars(3:6) = Glc amplitude, frq offset, fatting factor
%}
    
    % HDO peak parameters
    hdo_amp = fitvars(1);
    hdo_loc = fitvars(2);
    hdo_t2s = fitvars(3)/1000;
    
    % Convert frequency axis from PPM to Hz
    working_frq = 46.1005; % MHz
    
    
    %% Calculate HDO peak
    hz_ax = ppm_ax * working_frq;
    hdo_loc = hdo_loc * working_frq;
    r2s = 1 / hdo_t2s;
    w = hz_ax - hdo_loc;
    real_hdo = r2s ./ ( (2*pi*w).^2 + r2s^2 );
    imag_hdo = (2*pi*w*1j) ./ ( (2*pi*w).^2 + r2s^2 );
    hdo_spec = real_hdo + imag_hdo;
    hdo_spec = hdo_amp * hdo_spec / sum(abs(hdo_spec),'all');


    %% Add in Glc peak
    % These are the fit values from 4/28/2026
    amps  = [0.5957,   0.8214,   0.2075,   0.1308];          % Normalized peak heights 
    locs  = [-0.3530,  0.0107,   0.8708,   1.4845];          % Peak frq offset in PPM 
    t2s   = [22.5707,  13.9687,  17.8497,  11.5463]/1000;    % T2s, convert ms to s
    
    % Modulate the fitted glucose spectrum based on fit parameters
    glob_amp = fitvars(4);  % Increase or decrease spectrum AUC
    glob_off = fitvars(5);  % Move spectrum left/right
    glob_t2s = fitvars(6);  % Make spectrum thinner or fatter
    locs = locs + glob_off;
    locs = locs * working_frq;
    t2s = t2s * glob_t2s;

    % Build the spectral model
    gluc_peaks = zeros( 4,length(ppm_ax) );
    sum_spec = zeros( 1,length(ppm_ax) );
    for i = 1:4
        w = hz_ax - locs(i); 
        r2s = 1 / t2s(i);
        
        real_spec = r2s./((2*pi*w).^2+r2s^2);
        imag_spec = (2*pi*w*1j)./((2*pi*w).^2+r2s^2);
        spec = real_spec + imag_spec; 
        spec = amps(i) * spec / max( abs(spec) );

        sum_spec = sum_spec + spec;
        gluc_peaks(i,:) = spec;
    end
    
    % Normalize to make the amplitude meaningful
    complex_glc = glob_amp * sum_spec / sum(abs(sum_spec),'all'); 
    gluc_peaks = glob_amp * gluc_peaks ./ sum(abs(sum_spec),'all');
    

    %% Handle output variables
    full_spec = hdo_spec + complex_glc; 
    ind_peaks = [complex_glc; hdo_spec];

    if nargin < 3
        resid = full_spec;
    else
        resid = abs(full_spec) - abs(data); 
        resid = resid(:);
    end
end