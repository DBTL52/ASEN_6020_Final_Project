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
figSave = false;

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
figure()
scatter(x,y,36,"black","Marker","*")
hold on
EarthX = -mu;
MoonX = 1-mu;
scatter(EarthX,0,36,"blue","filled")
scatter(MoonX,0,36,"black","filled")
scatter(L4(1),L4(2),36,"cyan","filled")
scatter(L5(1),L5(2),36,"cyan","filled")
hold off
grid on
axis equal
% Show plot in figure pop-up
if figPop == 0; set(gcf,'Visible','off'); end
% Save figure
if figSave == 1
    figName = get(gcf,"Name");
    saveas(gcf, pwd + "\Figures\" + figName + ".png")
end

%% L4
% Set end time array
tend = [0.5,1,.5*pi,pi,1.5*pi];

% Set xi arrray
xi = 0.1:0.1:0.9;

% Set X0 array
c = out.Iterations;
X0_array = transpose(out.("Iteration" + c).X(1:4,1:4));

% Change X0
for x0idx = 1:size(X0_array,2)
    solNum = 0;
    % Inital conditions
    X0 = X0_array(:,x0idx);
    P_0 = [0;0;-(X0(3:4)./norm(X0(3:4))).*0.01];
    XP0 = [X0;P_0];
    % Final Conditions
    r_f = L4;   v_f = [0;0];
    Xf = [r_f;v_f];
    % Change time
    for timeidx = 1:length(tend)
        % Change tspan
        tspan = linspace(0,tend(timeidx),200);
        % Change xi
        for xiidx = 1:length(xi)
            % Make name string
            namestr = "L4 X0 " + string(x0idx);
            % Run Single shooting
            out = singleShootingContFun(XP0,Xf,mu,tspan,xi(xiidx),namestr);
            
            % If solution failed, kick it harder
            c = out.Iterations;
            if ~out.("Iteration" + c).flag
                P0Array = 0.02:0.01:0.1;
                for pidx = 1:length(P0Array)
                    P_01 = [0;0;-(X0(3:4)./norm(X0(3:4))).*P0Array(pidx)];
                    XP01 = [X0;P_01];
                    % Make name string
                    namestr = "L4 X0 " + string(x0idx) + "." + string(pidx);
                    % Run Single shooting
                    out = singleShootingContFun(XP01,Xf,mu,tspan,xi(xiidx),namestr);
                    % If it passed, then move on from kicking
                    c = out.Iterations;
                    if out.("Iteration" + c).flag
                        break
                    end
                % for end
                end
            % If end
            end
            % If a solution found, save it
            c = out.Iterations;
            if out.("Iteration" + c).flag
                solNum = solNum + 1;
                results.("X0_" + string(x0idx)).("sol_" + solNum).X = ...
                    out.("Iteration" + c).X;
                results.("X0_" + string(x0idx)).("sol_" + solNum).t = ...
                    out.("Iteration" + c).t;
                results.("X0_" + string(x0idx)).("sol_" + solNum).X0 = ...
                    out.("Iteration" + c).X0;
                results.("X0_" + string(x0idx)).("sol_" + solNum).time =...
                    out.("Iteration" + c).t;
                u = nan(length(out.("Iteration" + c).t),2);
                for idx = 1:length(out.("Iteration" + c).t)
                    X = transpose(out.("Iteration" + c).X(idx,:));
                    [~,u(idx,:)] = NondimenThreeBodyProblemEOM(X,mu);
                end
                results.("X0_" + string(x0idx)).("sol_" + solNum).u = u;
                results.("X0_" + string(x0idx)).("sol_" + solNum).uMax =...
                    max(vecnorm(u,2,2));
            end
            % If it passed, then move on from kicking
            c = out.Iterations;
            if out.("Iteration" + c).flag
                break
            end
        % End change xi
        end
    % End change tend
    end
% end change x0
end

%% Plot stuff
plotsolution(results,L4,L5,mu)


%% End of Code
toc