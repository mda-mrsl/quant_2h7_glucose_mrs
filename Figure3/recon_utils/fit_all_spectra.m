function [spectra, popt, pk_data] = fit_all_spectra(data, freq_ax, taxis, hdo_fwhm)


    %% Infer reasonable fitting parameters from typical experimental setup
    [n_reps,~] = size(data); 
    n_fits = 10;
    noise_guess = mean(data(1,1:10));
    guess_spread = 0.05;
    spec_max = max( real(data), [], 'all' );
    min_na_hdo = mean( max( data(taxis<0,:), [], 2 ) );

    %    Noise-Floor  HDO: FWHM,    Center,  D7G: R2s-Fac, Offset
    p0 = [noise_guess,  hdo_fwhm,     4.7,           1,       0  ];
    lb = [     0,       hdo_fwhm*0.9, 4.6,          0.6,    -0.2 ];
    ub = [noise_guess,  hdo_fwhm*1.1, 5.0,          2.5,      0.2  ];

    % Guesses and bounds for relative peak heights
    pk_guess = spec_max/2 * ones(2,n_reps);
    pk_guess(2,:) = min_na_hdo*ones(1,n_reps);
    pk_lb = [zeros(1,n_reps); min_na_hdo*ones(1,n_reps)];
    pk_ub = spec_max * ones(2,n_reps);

    pk_ub(2,taxis<0) = min_na_hdo;%*ones(size(pk_ub(taxis<0,2)));

    % Force low or no D7G prior to infusion
    pk_guess(1, taxis<0 ) = 0;
    pk_ub(1, taxis<0) = 0;

    % Combine all guesses and bounds together
    p0 = [p0(:)', pk_guess(:)'];
    lb = [lb(:)', pk_lb(:)'];
    ub = [ub(:)', pk_ub(:)']; 
    
   
    %% Perform the fitting
    jbopts = optimset('display', 'off');
    bestresid = Inf;  
    for ii = 1:n_fits
        guess = zeros(size(p0)); 
        for jj = 1:length(p0)
            this_guess = normrnd(p0(jj), abs(guess_spread*p0(jj)));
            guess(jj) = abs(this_guess);
        end
        guess = min(guess, ub);
        guess = max(guess, lb);
    
        [fits, resid] = lsqnonlin(@(x) spec_err(x, freq_ax, data, taxis),...
            guess, lb, ub, jbopts);

        if resid < bestresid
            bestresid = resid;
            bestfits = fits;
        end
    end
    
    popt = bestfits;
    spectra = spec_err(popt, freq_ax);
    
    % Mean to plot the FWHM integrals as PK data
    % -- will normalize later, but need to account for relative thickness
    %       of D7G and HDO peaks
    pk_data = popt(6:end);
    pk_data = reshape(pk_data, 2,[]);
    % Convert from peak height to FWHM integral using Lorentzian shape factor
    % These numbers come from fitted D7G spectral shape, peak amplitdue*R2star
    d7g_fac = 0.1856*1.4417 + 0.17336*0.5603 + 0.6644*1.0253 + 0.7128*1.2471;
    d7g_fac = d7g_fac * popt(4);
    hdo_fac = 1 * popt(2);  % <-- FWHM integral proportional to peak amplitude times R2*

    pk_data(1,:) = d7g_fac * pk_data(1,:);
    pk_data(2,:) = hdo_fac * pk_data(2,:);

end