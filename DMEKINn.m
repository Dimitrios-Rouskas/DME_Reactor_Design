function dx = DMEKIN(z, x)
    % Parameters
    D = 2; % Reactor diameter (m)
    rhob = 2010; % Catalyst bed density (kg/m^3)
    Ac =  (pi * D^2) / 4; % Cross-sectional area (m^2)
    R = 8.314; % Universal gas constant (J/mol*K)
    Q = 14.63; % Volumetric flow rate (m^3/s)
   
    % State variables
    Fmeoh = x(1); % Methanol flow rate (mol/s)
    FDME = x(2);  % DME flow rate (mol/s)
    FH2O = x(3);  % Water flow rate (mol/s)
    FT = FH2O + FDME + Fmeoh; % Total molar flow rate (mol/s)
    T = x(4);     % Temperature (K)

    %---------------------------------------------------------------------
    xmeoh=Fmeoh/FT; % methanol mole franction
    xDme=FDME/FT;   % DME mole franction
    xWater=FH2O/FT; % Water mole franction

% Specific heat capacities (J/mol*K)
    CPW = -(10^(-6))*T^2+0.0145*T+28.069; %(J/mol*K)
    CPDME = -2*10^(-12)*T^4+(2*10^(-8))*T^3-(10^(-4))*T^2+0.2019*T+12.949; %(J/mol*K) 
    CPMEOH = -10^(-12)*T^4+(10^(-8))*T^3-(6*10^(-5))*T^2+0.1299*T+11.273; % (J/mol*K)

    T0=273+25;

    % numerically calculation of integration CpDT 
    nc=1000; %descretazation

    DT=(T-T0)/nc; %Step
    Cpt=0;
    for i=0:nc
    T=T0 + DT*i;
    if i==0 && i==nc
        a=0.5;
    else
        a=1;
    end
    Cpt=Cpt+DT*a*(CPW+CPDME-2*CPMEOH)*10^(-3); %kJ/mol
    end

    % Specific heat of the mixture (KJ/mol*K)
    Cpmix = (xmeoh*CPMEOH+xDme*CPDME+CPW*xWater)*10^(-3);

    % Partial pressures (Pa)
    PMeOH = Fmeoh * R * T / Q;
    PDME = FDME * R * T / Q;
    PWater = FH2O * R * T / Q;

    % Rate constant
    k_prime = 1457.024 *0.27777*exp(-78072.55 / (R * T)); % mol/(kg_cat * s)

    % Equilibrium constant
    Keq = exp(4019 / T + 3.7071 * log(T) - 2.783 * 10^(-3) * T + ...
               3.8 * 10^(-7) * T^2 - (6.561 * 10^4) / T^3 - 26.64);

    % Reaction rate
    r = k_prime * PMeOH^0.55 * (1 - PDME * PWater / (Keq * PMeOH^2));

    % Enthalpy of reaction
    DHrxn = -23.6 + Cpt; % kJ/mol

    % Differential equations
    dx = zeros(4, 1);
    dx(1) = -Ac * rhob * r;              % Methanol consumption
    dx(2) = Ac * rhob * r / 2;           % DME formation
    dx(3) = Ac * rhob * r / 2;           % Water formation             
    dx(4) = -Ac / (FT * Cpmix) * ...
            (-rhob * (-r * (DHrxn))); % Energy balance
    
end

