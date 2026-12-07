%% run_and_plot.m
% Runs one of the closed-loop Simulink models of the quadrotor,
% plots the main signals and shows a 3D animation of the flight.
%
% Usage: choose the model below, then run this script from any folder.

close all
clear
clc

%% 1) Which model to simulate, and whether to save the animation as a GIF
% 'hover_pd'     : attitude + altitude stabilization (PD, full state)
% 'position_pd'  : cascaded position control (PD, full state)
% 'position_pid' : cascaded position control (6 PID blocks, rotor saturation)
model = 'position_pid';

saveGif  = false;   % true -> also writes <repo>/media/animation_<model>.gif
fps      = 15;      % frames per second of the animation
speedup  = 2;       % 2 -> the animation runs twice as fast as real time
animWindow = [0 20];  % simulated time interval shown in the animation [s]

%% 2) Where the model is
% This script lives in <repo>/scripts, the models in <repo>/models.
% Building the path from the script's own location makes it work on any PC.
scriptDir = fileparts(mfilename('fullpath'));   % <repo>/scripts
repoRoot  = fileparts(scriptDir);               % <repo>
modelsDir = fullfile(repoRoot, 'models');      % <repo>/models
addpath(modelsDir)                              % let MATLAB find the models

%% 3) Parameters read by the Simulink models (base workspace)
tmax  = 50;               % simulation time [s]
g     = 9.81;             % gravity [m/s^2]
k     = 2.980e-6;         % rotor lift constant [N/(rad/s)^2]
m     = 0.468;            % mass [kg]
w_bar = 1000;             % rotor speed saturation [rad/s]

% Initial state Q0 = [x; y; z; phi; theta; psi; dx; dy; dz; dphi; dtheta; dpsi]
Q0 = [4; 4; -5;
      deg2rad(-10); deg2rad(-20); deg2rad(10);
      0; 0; 0;
      0; 0; 0];

u0  = ones(4,1)*675;      % constant rotor speeds (open-loop testing)
w_h = sqrt(m*g/(4*k));    % rotor speed for hovering [rad/s]

%% 4) Simulation
out = sim(model, 'StopTime', num2str(tmax));

% Logged signals
t  = out.tout;
QQ = squeeze(out.Q.Data);   % states
WW = squeeze(out.W.Data);   % rotor speeds w1..w4

% Depending on the model, signals are logged as (time x n) or (n x time):
% make both of them (time x n).
if size(QQ,1) ~= numel(t), QQ = QQ.'; end
if size(WW,1) ~= numel(t), WW = WW.'; end

%% 5) Plots
figure;
plot(t, QQ(:,1), t, QQ(:,2), t, QQ(:,3));
legend('x','y','z'); xlabel('t (s)'); ylabel('position (m)'); grid on;
title('Position');

figure;
plot(t, rad2deg(QQ(:,4)), t, rad2deg(QQ(:,5)), t, rad2deg(QQ(:,6)));
legend('\phi','\theta','\psi'); xlabel('t (s)'); ylabel('angle (deg)'); grid on;
title('Attitude (Euler angles)');

figure;
plot(t, QQ(:,7), t, QQ(:,8), t, QQ(:,9));
legend('dx','dy','dz'); xlabel('t (s)'); ylabel('velocity (m/s)'); grid on;
title('Linear velocity');

figure;
plot(t, WW(:,1), t, WW(:,2), t, WW(:,3), t, WW(:,4));
legend('\omega_1','\omega_2','\omega_3','\omega_4'); xlabel('t (s)');
ylabel('rotor speed (rad/s)'); grid on;
title('Rotor speeds');

%% 6) 3D animation
% l = 0.225;   % real arm length [m]
l = 0.8;       % longer arm, only for a clearer visualization

% The solver uses a variable step, so the samples in t are NOT equally
% spaced. Drawing one frame per sample would make the drone look faster or
% slower depending on the step size. Resample on a uniform time grid:
% each frame then corresponds to the same amount of simulated time.
tA = (animWindow(1) : speedup/fps : min(animWindow(2), t(end))).';   % uniform time grid
[tu, iu] = unique(t);                         % drop repeated time stamps (zero crossings)
QA = interp1(tu, QQ(iu,1:6), tA);             % positions and angles on tA

x = QA(:,1); y = QA(:,2); z = QA(:,3);
phi = QA(:,4); theta = QA(:,5); psi = QA(:,6);
N = length(tA);

% Dedicated, undocked window: every graphics call below names its target
% (fig / ax) explicitly, instead of relying on the "current" figure/axes.
fig = figure('Name', 'Quadrotor animation', 'NumberTitle', 'off', ...
             'WindowStyle', 'normal', 'Color', 'w', ...
             'Position', [100 100 480 420]);   % fixed size -> fixed GIF size
ax = axes(fig);
hold(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal'); view(ax, 3)
xlabel(ax, 'X'); ylabel(ax, 'Y'); zlabel(ax, 'Z')

margin = 1;
% Axis limits and dashed trajectory use the WHOLE simulation,
% so the window shown in the animation is put in context
xlim(ax, [min(QQ(:,1))-margin max(QQ(:,1))+margin])
ylim(ax, [min(QQ(:,2))-margin max(QQ(:,2))+margin])
zlim(ax, [min(QQ(:,3))-margin max(QQ(:,3))+margin])

% Trajectory
plot3(ax, QQ(:,1), QQ(:,2), QQ(:,3), 'k--', DisplayName = '\xi(t)')

% Drone body: two arms and the center of mass
arm1 = plot3(ax, [0 0],[0 0],[0 0], 'LineWidth',4, 'Color','blue',  DisplayName = 'arm_1');
arm2 = plot3(ax, [0 0],[0 0],[0 0], 'LineWidth',4, 'Color','green', DisplayName = 'arm_2');
cg   = plot3(ax, 0,0,0,'o', 'MarkerSize',8, 'MarkerFaceColor','k', DisplayName = 'C_M');

% Ground plane z = 0 and target position
[X,Y] = meshgrid(-10:0.5:10, -10:0.5:10);
surf(ax, X, Y, zeros(size(X)), 'FaceAlpha',0.3, 'EdgeColor','none', DisplayName = 'z=0');
plot3(ax, 0,0,0,'ro', LineWidth = 2, DisplayName = '\xi_d')
legend(ax)
ttl = title(ax, sprintf('t = %.1f s', tA(1)));

gifFile = fullfile(repoRoot, 'media', ['animation_' model '.gif']);

for i = 1:N
    p = [x(i); y(i); z(i)];   % position

    % Rotation matrix body -> inertial, R = Rz(psi)*Ry(theta)*Rx(phi)
    ph = phi(i); th = theta(i); ps = psi(i);
    Rx = [1 0 0; 0 cos(ph) -sin(ph); 0 sin(ph) cos(ph)];
    Ry = [cos(th) 0 sin(th); 0 1 0; -sin(th) 0 cos(th)];
    Rz = [cos(ps) -sin(ps) 0; sin(ps) cos(ps) 0; 0 0 1];
    R  = Rz*Ry*Rx;

    % Arm end points in the inertial frame
    b1 = R*[ l;0;0];  b2 = R*[-l;0;0];   % x arm
    b3 = R*[0; l;0];  b4 = R*[0;-l;0];   % y arm

    set(arm1, 'XData', p(1)+[b1(1) b2(1)], 'YData', p(2)+[b1(2) b2(2)], 'ZData', p(3)+[b1(3) b2(3)])
    set(arm2, 'XData', p(1)+[b3(1) b4(1)], 'YData', p(2)+[b3(2) b4(2)], 'ZData', p(3)+[b3(3) b4(3)])
    set(cg,   'XData', p(1), 'YData', p(2), 'ZData', p(3))

    ttl.String = sprintf('t = %.1f s', tA(i));
    drawnow

    if saveGif
        % Grab the figure as an image and append it to the GIF
        [img, cmap] = rgb2ind(frame2im(getframe(fig)), 128);
        if i == 1
            imwrite(img, cmap, gifFile, 'gif', 'LoopCount', Inf, 'DelayTime', 1/fps);
        else
            imwrite(img, cmap, gifFile, 'gif', 'WriteMode', 'append', 'DelayTime', 1/fps);
        end
    else
        pause(1/fps)   % play at the chosen speed
    end
end

if saveGif
    fprintf('GIF saved to %s\n', gifFile);
end
