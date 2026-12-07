%% open_loop_test.m
% Open-loop test of the quadrotor dynamic model (Euler-Lagrange).
% All rotors spin at the same constant speed: the drone should move
% only along z, with zero roll, pitch and yaw.
clear
close all
clc

% Physical parameters (from T. Luukkonen, Modelling and Control of Quadcopter, 2011)
params.g = 9.81; 
params.m = 0.468; params.l = 0.225; params.k = 2.980*10^(-6);
params.b = 1.140*10^(-7); params.IM = 3.357*10^(-5);
params.Ix = 4.856*10^(-3); params.Iy = 4.856*10^(-3); params.Iz = 8.801*10^(-3);
params.Ax = 0.25; params.Ay = 0.25; params.Az = 0.25;

%% Simulation
tspan = [0, 2];
opts  = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'MaxStep', 1e-4);
Q0 = zeros(12,1);
u = ones(4,1)*675;   % constant rotor speeds [rad/s]


fprintf('Simulation with ode45...\n');
[t, QQ] = ode45(@(t, Q) quadcopter(t,Q,u,params), tspan, Q0, opts);
fprintf('Simulation completed with steps: %d \n', length(t));

%% Plots
figure()
plot(t,QQ(:,3),'-b',DisplayName='z')
hold on
plot(t,QQ(:,9),'-r',DisplayName='dz')
grid on
legend(Interpreter="latex")
title('z axis motion')

figure()
plot(t,QQ(:,4),'-r',DisplayName='\phi')
hold on
plot(t,QQ(:,5),'-g',DisplayName='\theta')
plot(t,QQ(:,6),'-b',DisplayName='\psi')
grid on
legend(Interpreter="latex")
title('Angles')




function dQ = quadcopter(t,Q,u,params)
    % Quadrotor dynamics: dQ = f(Q,u)
    % State Q = [x y z phi theta psi, dx dy dz dphi dtheta dpsi]'
    % Input u = rotor angular speeds w1..w4 [rad/s]

    % Model parameters
    g = params.g; 
    m = params.m; l = params.l; k = params.k;
    b = params.b; IM = params.IM;
    Ix = params.Ix; Iy = params.Iy; Iz = params.Iz;
    Ax = params.Ax; Ay = params.Ay; Az = params.Az;

    w1 = u(1);
    w2 = u(2); w3 = u(3); w4 = u(4);

    T = k*(w1^2+w2^2+w3^2+w4^2);
    tau_B = [l*k*(-w2^2+w4^2);
        l*k*(-w1^2+w3^2);
        b*(w1^2-w2^2+w3^2-w4^2)];
    % Total thrust T and body torques tau_B (yaw signs follow the rotor spin directions)

    x = Q(1); y = Q(2); z = Q(3); phi = Q(4); 
    theta = Q(5); psi = Q(6);

    dx = Q(7); dy = Q(8); dz = Q(9); dphi = Q(10); 
    dtheta = Q(11); dpsi = Q(12);

    dQ(1:6,1) = Q(7:12,1); % kinematics: derivative of positions/angles = velocities

    % Linear accelerations (Newton, inertial frame, with linear drag)
    vv = [cos(psi)*sin(theta)*cos(phi) + sin(psi)*sin(phi);
        sin(psi)*sin(theta)*cos(phi) - cos(psi)*sin(phi);
        cos(theta)*cos(phi)];   % third column of R
    
    dQ(7:9,1) = -g*[0;0;1] + T/m * vv - 1/m*[Ax*dx;Ay*dy;Az*dz];

    % Angular accelerations: J(eta)*ddeta + C(eta,deta)*deta = tau_B
    J_33 = Ix*sin(theta)^2+Iy*sin(phi)^2*cos(theta)^2+Iz*cos(phi)^2*cos(theta)^2;
    J = [Ix, 0 , -Ix*sin(theta);
        0, (Iy*cos(phi)^2+Iz*sin(phi)^2), (Iy-Iz)*cos(phi)*sin(phi)*cos(theta);
        -Ix*sin(theta), (Iy-Iz)*cos(phi)*sin(phi)*cos(theta), J_33]; 

    inv_J = inv(J + eye(3)*10^(-3)); % Tikhonov regularization of the inverse

    % Compact notation
    Sphi = sin(phi);    Cphi = cos(phi);
    Sthe = sin(theta);  Cthe = cos(theta);
 
    % Coriolis matrix C(eta,deta) entries
 
    C11 = 0;
 
    C12 = (Iy - Iz) * (dtheta*Cphi*Sphi + dpsi*Sphi^2*Cthe) ...
        + (Iz - Iy) *  dpsi*Cphi^2*Cthe ...
        - Ix * dpsi*Cthe;
 
    C13 = (Iz - Iy) * dpsi*Cphi*Sphi*Cthe^2;
 
    C21 = (Iz - Iy) * (dtheta*Cphi*Sphi + dpsi*Sphi*Cthe) ...
        + (Iy - Iz) *  dpsi*Cphi^2*Cthe ...
        + Ix * dpsi*Cthe;
 
    C22 = (Iz - Iy) * dphi*Cphi*Sphi;
 
    C23 = - Ix*dpsi*Sthe*Cthe ...
          + Iy*dpsi*Sphi^2*Sthe*Cthe ...
          + Iz*dpsi*Cphi^2*Sthe*Cthe;
 
    C31 = (Iy - Iz) * dpsi*Cthe^2*Sphi*Cphi ...
          - Ix*dtheta*Cthe;
 
    C32 = (Iz - Iy) * (dtheta*Cphi*Sphi*Sthe + dphi*Sphi^2*Cthe) ...
        + (Iy - Iz) *  dphi*Cphi^2*Cthe ...
        + Ix*dpsi*Sthe*Cthe ...
        - Iy*dpsi*Sphi^2*Sthe*Cthe ...
        - Iz*dpsi*Cphi^2*Sthe*Cthe;
 
    C33 = (Iy - Iz) * dphi*Cphi*Sphi*Cthe^2 ...
          - Iy*dtheta*Sphi^2*Cthe*Sthe ...
          - Iz*dtheta*Cphi^2*Cthe*Sthe ...
          + Ix*dtheta*Cthe*Sthe;
 
    % Assemble C
    C = [ C11, C12, C13 ;
          C21, C22, C23 ;
          C31, C32, C33 ];
    
    % Equations of motion
    dQ(10:12,1) = inv_J * (tau_B - C * [dphi;dtheta;dpsi]);
end