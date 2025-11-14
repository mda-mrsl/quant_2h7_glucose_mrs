function [time_curves] = model_a(vec, taxis, t_inj)
    % fidelity = 6;  % <-- Points between measurements to model. Must be an even number

    %{
    Full model is from 9/11/2025 meeting with Matt Merritt and Banknson.
    
    [1] Cerebral glucose delivery, transport and metabolism: Theory and modeling using four, three, and two tissue compartments
            - Seidemo, ... , van Zijl -- 2025
    %}

    m      = vec(1);
    mu     = vec(2);
    tmax_1 = vec(3);
    RaL    = vec(4);
    Vmax_3 = vec(5);
    Vmax_4 = vec(6);
    k5     = vec(7);
    k56    = vec(8);
    vb     = vec(9);
    ven    = vec(10);
    vef    = vec(11);
    
    ve = (1-vb) * vef;
    vc = 1-vb-ve-ven;
    if nargin < 3
        tf = 0.5;
    else
        tf = t_inj;
    end

    % Establish known affinities ** our rate constants are going to be wrong until we get our signal in absolute units
    kt_1 = 5.5; % <-- called 4-7mM in [1] (Step 4) 
    km_3 = 4;   % <-- [1] just says this should be lower than kt_1 ?!?!
    km_4 = 1.5; % <-- Just assumed by [1]?!? This paper is all over the place

    % Find first time point after injection
    [~,start] = min( abs(taxis) );
    if taxis(start) < 0
        start = start + 1;  % Start = idx of first time point after the infusion
    end

    m_partial = taxis(start) * m / tf; 

    ntp = length(taxis); 
    S = zeros(6,ntp);
    S(:,start-1) = [m_partial;0;0;0;0;0];  
    S(:,start)   = [m;0;0;0;0;0];  % This doesn't account for metabolism during first time point
    for t = start+1:ntp
        
        Gp  = S(1,t-1);
        Gen = S(2,t-1);
        Ge  = S(3,t-1);
        G6p = S(4,t-1);
        Pyr = S(5,t-1);
        Hdo = S(6,t-1);

        % Establish all our MM rates
        k1L = tmax_1 / (Gp + Gen + kt_1);
        k2L = k1L;
        k1a = RaL * tmax_1 / (Gen + Ge + kt_1);
        k2a = k1a;
        k3  = Vmax_3 / (Ge + km_3); 
        k4  = Vmax_4 / (G6p + km_4); 

        % Model in open form
        dGp  = -mu*Gp;
        dGen = k1L*Gp + k2a*Ge - k2L*Gen - k1a*Gen; 
        dGe  = k1a*Gen - k2a*Ge - k3*Ge;
        dG6p = k3*Ge - k4*G6p;
        dPyr = 2*k4*G6p - (k5+k56);
        dHdo = 4*k4*G6p + 3*k5*Pyr; 

        dS = [dGp; dGen; dGe; dG6p; dPyr; dHdo];
        dt = taxis(t) - taxis(t-1);
        S(:,t) = dS*dt + S(:,t-1);
    end

    time_curves = [vb*S(1,:) + ven*S(2,:) + ve*S(2,:) + vc*S(3,:); vc*S(end,:)];

end