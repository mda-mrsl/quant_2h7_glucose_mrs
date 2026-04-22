function [time_curves, ind_peaks] = dummy(vec, taxis, ~)
    % fidelity = 6;  % <-- Points between measurements to model. Must be an even number

    %{
        Dummy model to check if we can do the good good recon on simulated
        data.
    %}

    m         = vec(1) * 100;
    mu        = vec(2);
    hdo_slope = vec(3);

    d7g_t = m*exp(-mu*taxis);
    d7g_t(taxis<0) = 0; 
    hdo_t = hdo_slope * taxis; 
    hdo_t(taxis<0) = 0;
    time_curves = [d7g_t; hdo_t];

    ind_peaks = time_curves;

end