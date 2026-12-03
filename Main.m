%% Decker Lazzeri 6020 Project Main
% This is the main code for the ASEN 6020 Final Project by Decker Lazzeri

%% Initialize
clc; clear; close all
tic
set(groot,'DefaultAxesYLimitMethod','padded')
set(groot,'DefaultAxesXLimitMethod','padded')

%% User Booleans
% Have figures in a pop-up window Boolean
figPop = true;

% Save figures Boolean
figSave = true;

% Plot Font Size
fSize = 16;
lWidth = 2;

% Section display string
secStr = ['###################################\n' ...
          '-----------  Problem %.0f  -----------\n' ...
          '###################################\n'];

% Colors
rgb = orderedcolors("gem12");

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

c = out.Iterations;
x = out.("Iteration" + c).X(:,1);
y = out.("Iteration" + c).X(:,2);
figure(name="CR3BP")
scatter(x,y,72,"black","Marker","*",DisplayName="S/C Start Points")
hold on
EarthX = -mu;
MoonX = 1-mu;
scatter(EarthX,0,108,rgb(1,:),"filled",DisplayName="Earth")
scatter(MoonX,0,72,rgb(12,:),"filled",DisplayName="Moon")
scatter(L4(1),L4(2),72,rgb(10,:),"filled","Marker","square",DisplayName="L4")
scatter(L5(1),L5(2),72,rgb(10,:),"filled","Marker","diamond",DisplayName="L5")
hold off
grid on
axis equal
legend(Interpreter="latex")
title("Circular Restricted 3 Body Problem")
fontsize(fSize,"points")
xlabel("X-Position")
ylabel("Y-Position")
% Show plot in figure pop-up
if figPop == 0; set(gcf,'Visible','off'); end
% Save figure
if figSave == 1
    figName = get(gcf,"Name");
    saveas(gcf, pwd + "\Figures\" + figName + ".png")
end

%% Run Trajectories
% Set end time array
tend = [0.5,1,.5*pi,pi,1.5*pi];

% Set xi arrray
xi = 0.1:0.1:0.9;

% Set X0 array
c = out.Iterations;
X0_array = transpose(out.("Iteration" + c).X(1:4,1:4));

%runTrajectories(L4,L5,X0_array,tend,mu)


%% Plot stuff

L4results = load("Data\L4Results_01-Dec-2026_19-07-51.mat");

L5results = load("Data\L5Results_01-Dec-2026_19-07-51.mat");

%plotsolution(L4results.results,L4,L5,mu,figSave,figPop)

X = L4results.results.X0_1.sol_1.X;
u = L4results.results.X0_1.sol_1.u;
Pr = X(:,5:6);  Pv = X(:,7:8);
H = nan(size(X,1),1);
for idx = 1:size(X,1)
    % vectors
    xy = X(idx,1:2)';
    dxdy = X(idx,3:4)';
    pr = X(idx,5:6)';
    pv = X(idx,7:8)';

    % Get partials
    [Vx,Vy,~,~,~] = getPartials(dxdy(1),dxdy(2),mu);
    
    % Get Acceleration
    ddxddy = [2*dxdy(2)+Vx+u(idx,1);-2*dxdy(1)+Vy+u(idx,2)];

    % Calculate Hameltonian
    H(idx) = transpose(pr)*dxdy + transpose(pv)*ddxddy - .5*norm(pv).^2;
end

figure()
plot(H)
%% End of Code
toc