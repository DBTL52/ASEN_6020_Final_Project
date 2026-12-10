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
rgbEarth = orderedcolors("earth");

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
scatter(EarthX,0,108,rgbEarth(4,:),"filled",DisplayName="Earth")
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


%% Plot stuff
% Load in L4
L4results1 = load("Data\L4Results_09-Dec-2026_16-33-09.mat");
L4results2 = load("Data\L4Results_01-Dec-2026_19-07-51.mat");
L4results3 = load("Data\L4Results_09-Dec-2026_20-36-01.mat");

% Load in L5
L5results1 = load("Data\L5Results_09-Dec-2026_16-33-09.mat");
L5results2 = load("Data\L5Results_01-Dec-2026_19-07-51.mat");

% Plot L4
plotsolution(L4results1.results,L4,L5,mu,figSave,figPop,fSize,"L4_1_")
plotsolution(L4results2.results,L4,L5,mu,figSave,figPop,fSize,"L4_2_")
plotsolution(L4results3.results,L4,L5,mu,figSave,figPop,fSize,"L4_3_")

% Plot L5
plotsolution(L5results1.results,L4,L5,mu,figSave,figPop,fSize,"L5_1_")
plotsolution(L5results2.results,L4,L5,mu,figSave,figPop,fSize,"L5_2_")

% Plot interations example
figure(name="Interations")
tiles = tiledlayout(1,2);
interationEx = L4results1.results.X0_2.sol_4;
%interationEx = L4results1.results.X0_4.sol_2;
deliminator = [10;15;25;100];
nexttile
hold on
for idx = 1:length(deliminator)
    % Pull out interation
    X = interationEx.("interation_"+deliminator(idx));
    % Plot Interations
    x = X(:,1);
    y = X(:,2);
    plot(x,y,DisplayName="Iteration "+deliminator(idx))
    if deliminator(idx) == deliminator(end)
        scatter(EarthX,0,108,rgb(1,:),"filled",DisplayName="Earth")
        scatter(MoonX,0,72,rgb(12,:),"filled",DisplayName="Moon")
        scatter(L4(1),L4(2),72,rgb(10,:),"filled",...
            "Marker","square",DisplayName="L4")
    end
    
end
hold off
legend(Interpreter="latex",Location="best")
xlabel("X-Position")
ylabel("Y-Position")
title("Transfers")
axis square
grid on

nexttile
semilogy(interationEx.err)
title("Error")
ylabel("$||G||$",Interpreter="latex")
xlabel("Interations")
axis square
grid on

title(tiles,"Iterations Demonstration")

%% End of Code
toc