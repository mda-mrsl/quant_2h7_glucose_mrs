function [time_curves] = model_c(vec, taxis, t_inj)
    % fidelity = 6;  % <-- Points between measurements to model. Must be an even number

    %{
    Full model is from 9/11/2025 meeting with Matt Merritt and Banknson.
    
    Simplifications from full model:
     - Neglect the endothelial compartment
     - Assume G6P metabolism is very fast
    
    [1] Cerebral glucose delivery, transport and metabolism: Theory and modeling using four, three, and two tissue compartments
            - Seidemo, ... , van Zijl -- 2025
    %}

    m      = vec(1);
    mu     = vec(2);
    tmax_1 = vec(3);
    Vmax_3 = vec(4);
    k5     = vec(5);
    k56    = vec(6);
    vb     = vec(7);
    vef    = vec(8);  % Ve / Vc
    
    ve = (1-vb) * vef;
    vc = 1-vb-ve;
    if nargin < 3
        tf = 0.5;
    else
        tf = t_inj;
    end

    % Establish known affinities ** our rate constants are going to be wrong until we get our signal in absolute units
    kt_1 = 5.5; % <-- called 4-7mM in [1] (Step 4) 
    km_3 = 4;   % <-- [1] just says this should be lower than kt_1 ?!?!

    % Find first time point after injection
    [~,start] = min( abs(taxis) );
    if taxis(start) < 0
        start = start + 1;  % Start = idx of first time point after the infusion
    end

    m_partial = taxis(start) * m / tf; 

    ntp = length(taxis); 
    S = zeros(4,ntp);
    S(:,start-1) = [m_partial;0;0;0];  
    S(:,start)   = [m;0;0;0];  % This doesn't account for metabolism during first time point
    for t = start+1:ntp
        
        Gp  = S(1,t-1);
        Ge  = S(2,t-1);
        Pyr = S(3,t-1);
        Hdo = S(4,t-1);

        % Establish all MM rates
        k1 = tmax_1 / (Gp + Ge + kt_1);
        k2 = k1;
        k3 = Vmax_3 / (Ge + km_3);

        % Model in open form
        dGp  = -mu*Gp;
        dGe  = k1*Gp - k2*Ge - k3*Ge;
        dPyr = 2*k3*Ge - (k5+k56)*Pyr;
        dHdo = 4*k3*Ge + 3*k5*Pyr; 

        dS = [dGp; dGe; dPyr; dHdo];
        dt = taxis(t) - taxis(t-1);
        S(:,t) = dS*dt + S(:,t-1);
    end

    time_curves = [vb*S(1,:) + ve*S(2,:) ; vc*S(end,:)];

end