function [time_curves, ind_peaks] = model_e(vec, taxis, t_inj)
    % fidelity = 6;  % <-- Points between measurements to model. Must be an even number

    %{
    Can we fix that one weird data point by assuming the blood
    concentration increases instantaneously instead of gradually?
    %}

    % vec = [m    mu   kve   kglyc   vb]
    m   = vec(1) * 100;
    mu  = vec(2);
    kve = vec(3);
    kg  = vec(4);
    vb  = vec(5);
    % ve  = vec(8);
    % tf  = vec(9);

    ve = 1-vb; 
    if nargin < 3
        tf = 0.5;
    else
        tf = t_inj;
    end


    % Find first time point after injection
    [~,start] = min( abs(taxis) );
    if taxis(start) < 0
        start = start + 1;  % Start = idx of first time point after the infusion
    end

    m_partial = taxis(start) * m / tf; 

    ntp = length(taxis); 
    S = zeros(3,ntp);
    % S0 = [m; 0; 0];
    S(:,start-1) = [m_partial;0;0];  
    S(:,start)   = [m;0;0];  % This doesn't account for metabolism during first time point
    for t = start+1:ntp
        
        Gp  = S(1,t-1);
        Ge  = S(2,t-1);
        Hdo = S(3,t-1);

        dGp  = -mu*Gp;
        dGe  = kve/ve*Gp - (kve/ve+kg)*Ge;
        dHdo =                   4*kg*Ge;

        dS = [dGp; dGe; dHdo];
        dt = taxis(t) - taxis(t-1);
        S(:,t) = dS*dt + S(:,t-1);
        % S(1,t) = S(1,t) + m*inj_dt;
    end

    time_curves = [vb*S(1,:) + ve*S(2,:) ; ve*S(end,:)];
    ind_peaks = [vb*S(1,:); ve*S(2,:); ve*S(end,:)];

end