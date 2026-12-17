clear all; 
clc; 
close all;

addpath("functions","Trajectories\");

%Switch depending on which trajectory.
%Remember to alter initial guess.
traj_path = ".\Trajectories\circ_traj";
% traj_path = ".\Trajectories\eight_traj";
% traj_path = ".\Trajectories\adv_traj";

run(strcat(traj_path,".m"))
data = load(strcat(traj_path,".mat")); 

traj = data.traj;
ts = data.ts;

param = struct;

% Physical properties
param.l = 0.5;
param.M1 = 10;
param.M2 = 10;
param.Fbar = [-1e3 1e3];
param.phidotbar = 1e2; % Placeholder

% Model specific
param.dt = data.dt;
param.A = [zeros(4,2) eye(4,4); zeros(2,6)];
param.B = [zeros(4,2); eye(2,2)];

% PPC properties
param.e_inf = 0.1*[1 1].';
param.lu = 0.9;
param.lambda = [2.0 1.0].'; % The choice of lambda give widley different results
param.a = flip(poly(-1*param.lambda)); %Row vector % Need to have the negative here for the roots(lambdas).
param.rho_0 = 5*[1 1].';
param.rho_inf = param.lambda(1)*param.e_inf;
param.K = 1.0;
param.ebar = 1e1;

% RED specific
param.k = [6; 4.5; 4.182]; % Values borrowed from article.
param.kprim = param.k; % This exist if you want a different k for bootstrapping
param.DGF = @(x)sign(x)*(abs(x)^(1/2)+abs(x)^(3/2));
param.DGFprime = @(x)(3*abs(x)+1)/(2*sqrt(abs(x)) + eps );

% Initial conditions
y0 = [-0.01; 1.01; 0.01; 0.01; 0; 0];
ehat_0 = [0 0 0 0 0 0].';
xer0 = [y0; ehat_0; param.rho_0];

%% Simulation

tot = length(ts);
Y = zeros(length(xer0),tot);
Y(:,1) = xer0;
U = zeros(4,tot);
inputs = zeros(4,tot);
S = zeros(2,tot);

tic
for i = 1:tot-1
    % Standard forward Euler. 
    [temp,U(:,i+1),inputs(:,i+1),S(:,i+1)] = RED_APC(ts(i), Y(:,i), traj(1:2,i), param);
    Y(:,i+1) = Y(:,i) + param.dt*temp;
    % disp([num2str(i), '/', num2str(tot)])
end
t = toc;
disp("Simulation took " + t + " seconds.")

%% PLOTTING
APCplot(traj,ts,Y,U,inputs,S,param)
