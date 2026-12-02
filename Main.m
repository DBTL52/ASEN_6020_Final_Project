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




%% End of Code
toc