function xdot = DDE_DD(t, x, par)
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
% Reduced viral dynamics model
   
    % Virus
    beta = par(6);
    k = par(9);
    p = par(7);
    c = par(8);
    delta_E = par(10);
    Kd = par(11);

    xdot = zeros(4,1);

    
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
        xdot(3) = k*x(2) - delta_E*x(3)/(Kd + x(3));
    end

    % dV/dt
    if x(4) < 0
        x(4) = 0;
        xdot(4) = 0;
    else
        xdot(4) = p*x(3) - c*x(4);
    end


   
end