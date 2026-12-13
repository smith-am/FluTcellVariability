function xdot = DDE_I1(t, x, z, par)
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
% CD8+ T cell influenza infection model
    Z_tauM = z(8,1);

    % Virus
    beta = par(8);
    k = par(11);
    p = par(9);
    c = par(10); 
    delta = par(12);
    xi = par(13);
    tauE = par(15);
    delta_E = par(16);
    Kd = par(17);
    sigma = par(18);
    n = par(14); 
    K_sigma = par(19);
    d_R = par(20);
    zeta = par(21);

    a = n/tauE;
   
    xdot = zeros(8+n,1);

    if Z_tauM < 0
        Z_tauM = 0;
    end
    
    % dT/dt
    if x(1) < 0
        x(1) = 0;
        xdot(1) = 0;
    else
        xdot(1) = -beta*x(4)*x(1); 
    end

    % dI1/dt
    if x(2) < 0
        x(2) = 0;
        xdot(2) = 0;
    else
        xdot(2) = beta*x(4)*x(1) - k*x(2);
    end

    % dI2/dt
    if x(3) < 0
        x(3) = 0;
        xdot(3) = 0;
    else
        xdot(3) = k*x(2) - delta*x(3) - delta_E*x(5)*x(3)/(Kd + x(3));
    end

    % dV/dt
    if x(4) < 0
        x(4) = 0;
        xdot(4) = 0;
    else
        xdot(4) = p*x(3) - c*x(4);
    end

    % dE/dt
    if x(5) < 0
        x(5) = 0;
        xdot(5) = 0;
    else
        xdot(5) = sigma*x(2)*x(6)/(K_sigma+x(2))-d_R*x(7)+n/tauE*(x(end)-x(8));
    end

    % dEm/dt
    if x(6) < 0
        x(6) = 0;
        xdot(6) = 0;
    else
        xdot(6) = -sigma*x(2)*x(6)/(K_sigma+x(2));
    end

    % dEr/dt
    if x(7) < 0
        x(7) = 0;
        xdot(7) = 0;
    else
        xdot(7) = sigma*x(2)*x(6)/(K_sigma+x(2))-d_R*x(7);
    end

    % dEp/dt
    if x(8) < 0
        x(8) = 0;
        xdot(8) = 0;
    else
        xdot(8) = a*x(end)-a*x(8);
    end

    % dEm/dt
    if x(9) < 0
        x(9) = 0;
        xdot(9) = 0;
    else
        xdot(9) = zeta*Z_tauM;
    end

     % dEp/dt
    if x(10) < 0
        x(10) = 0;
        xdot(10) = 0;
    else
        xdot(10) =  xi*x(2)-n/tauE*x(10);  
    end

    for i=2:n
    xdot(9+i) = n/tauE*(x(9+i-1)-x(9+i));
    end


   
end