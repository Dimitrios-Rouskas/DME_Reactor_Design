%Integration space scale
vspan = 0:0.001:100;

% Initial Conditions: [FMeOH, FDME, FH2O, T]
Init_Cond = [1398; 0; 0; 475];

% Call ODE solver (Runge-Kutta 4th/5th order)
[z, X] = ode45(@DMEKINn, vspan, Init_Cond);

% Extract results
FMeOH = X(:, 1); % Methanol flow rate (mol/s)
FDME = X(:, 2);  % DME flow rate (mol/s)
FH2O = X(:, 3);  % Water flow rate (mol/s)
T = X(:, 4);     % Temperature (K)
% Plotting

figure (1);
plot(z, FMeOH, 'b-', 'LineWidth', 1.5);
xlabel('Reactor Length (m)');
ylabel('F_{MeOH} (mol/s)');
title('Methanol Flow Rate');
grid on;

figure(2);
plot(z, FDME, 'r-', 'LineWidth', 1.5);
xlabel('Reactor Length (m)');
ylabel('F_{DME} (mol/s)');
title('DME Flow Rate');
grid on;

figure(3);
plot(z, FH2O, 'g-', 'LineWidth', 1.5);
xlabel('Reactor Length (m)');
ylabel('F_{H2O} (mol/s)');
title('Water Flow Rate');
grid on;

figure(4);
plot(z, T, 'k-', 'LineWidth', 1.5);
xlabel('Reactor Length (m)');
ylabel('Temperature (K)');
title('Temperature Profile');

grid on;
