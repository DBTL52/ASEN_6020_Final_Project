%% Initialize
clc; clear; close all
tic
set(groot,'DefaultAxesYLimitMethod','padded')
set(groot,'DefaultAxesXLimitMethod','padded')

% Add function foulder
addpath("Functions")

%% System Parameters
mu = 0.0122;
[L1,L2,L3,L4,L5] = LagrangePoints(mu);

%% Find circular orbit
r = 0.1;
r_0 = [-mu-r;0];
v_circ = sqrt((1-mu)/r)-r;
t_f = 2.*pi.*sqrt((r^3)/(1-mu));
X0 = [r_0;0;v_circ];
tspan = linspace(0,t_f,5);
out = singleShootingFun(X0,mu,tspan," Circle");

%% Run Trajectories
% Set end time array
tend = [2.5].*pi;

% Set xi arrray
xi = 0.1:0.1:0.9;

% Set X0 array
c = out.Iterations;
X0_array = transpose(out.("Iteration" + c).X(1:4,1:4));

runTrajectories(L4,L5,X0_array,tend,mu)

%% Display finished
figure()
text(0.5,0.5,"FINISHED")

%% End of Code
toc