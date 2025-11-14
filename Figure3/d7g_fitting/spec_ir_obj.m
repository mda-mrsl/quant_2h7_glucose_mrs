function [resid] = spec_ir_obj(noise_floor,freq_ax,taus, fitvars, specs)
    
    Hm   = fitvars(1);
    Ht1  = fitvars(2);
    Ht2  = fitvars(3);
    Hloc = fitvars(4);
    Heta = fitvars(5);
    
    Gm   = fitvars(6);
    Gt1  = fitvars(7);
    Gt2  = fitvars(8);
    Gloc = fitvars(9);
    Geta = fitvars(10);

    hdo_ir = Hm * (1-Heta*exp(-taus/Ht1));
    hdo_ir = abs(hdo_ir);
    d7g_ir = Gm * (1-Geta*exp(-taus/Gt1));
    d7g_ir = abs(d7g_ir);

    n_spec = length(taus);

    x = [noise_floor, Ht2,Hloc, Gt2,Gloc];
    fit_specs = zeros( n_spec,length(freq_ax) );
    for i=1:n_spec
        ampl = [hdo_ir(i), d7g_ir(i)];
        fit_specs(i,:) = single_spec(x, ampl, freq_ax);
    end

    if nargin < 5
        fprintf('Returning the time curves....\n');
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