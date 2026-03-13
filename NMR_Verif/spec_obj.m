function [resid, ind] = spec_obj(noise_floor,freq_ax,taus, fitvars, specs)

    Ht2  = fitvars(1);
    Hloc = fitvars(2);
    Gt2  = fitvars(3);
    Gloc = fitvars(4);

    H_ampls = fitvars(5:2:end);
    G_ampls = fitvars(6:2:end);
    
    n_spec = length(taus);
    x = [noise_floor, Ht2,Hloc, Gt2,Gloc];
    fit_specs = zeros( n_spec,length(freq_ax) );

    ind = zeros(n_spec, 2, length(freq_ax));
    for i=1:n_spec
        ampl = [H_ampls(i), G_ampls(i)];
        [fit_specs(i,:), ind_peaks] = single_spec(x, ampl, freq_ax);
        ind(i, :, :) = ind_peaks;
    end


    if nargin < 5
        % fprintf('Returning the time curves....\n');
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