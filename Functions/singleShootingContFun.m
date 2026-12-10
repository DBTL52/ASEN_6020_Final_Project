function [data] = singleShootingContFun(X0,Xf,mu,tspan,xi,namestr)
%singleShootingFun is a single shooting algorithum that finds and optimal
%   control of a satillite in the CR3BP system.
%-----------------------inputs---------------------------------------------
%   X0 - (4,1) - The inital state vector  [x;y;dx;dy]
%   Xf - (4,1) - The final state vector  [x;y;dx;dy]
%   mu - double - mass parameter defining the relationship between the two
%       primaries
%   tspan - 1D array - The tspan variable to go into ODE
%   xi - double - the scaling factor that promotes numberical stability
%   namestr - string - A name that the user gives to display in command
%       window
%-----------------------outputs--------------------------------------------
%   data - struct - output structure type variable

% Display Start and Shooting
disp("####################### " + namestr +...
        " Shooting #######################")

% Display parameters
disp("----------------------")
fprintf("tf = %.5f      xi = %.5f\n",[tspan(end) xi])
disp("----------------------")

% Tighten Tolerances
opts = odeset('AbsTol',1e-12,'RelTol',1e-12);

% Get the inital positions/vec
InitalPos = X0(1:4);

% Get inital adjoint
P_0 = X0(5:end);

% Perform Shooting Algorithum
tol = 1e-10; % Set tolerance
c = 0;  % Initalize counter
G = ones(size(InitalPos));
errorArray = nan(50,1);
warning('off', 'MATLAB:ode113:IntegrationTolNotMet');
while abs(norm(G)) > tol
    % Update counter
    c = c + 1;

    lastwarn('');   % clear previous warning

    % Call ODE
    [t,X] = ode113(@(t,X) NondimenThreeBodyProblemEOM(X,mu),...
        tspan,X0,opts);

    % Calculate G
    G = Xf- transpose(X(end,1:4));

    % Save the error into the array
    if c <= length(errorArray)
        errorArray(c) = norm(G);
    else
        errorArray = [errorArray(2:end); norm(G)];
    end

    % If we cannot meet tolerances, then stop and marked failed
    [~, warnID] = lastwarn;
    if strcmp(warnID, 'MATLAB:ode113:IntegrationTolNotMet') ||...
            abs(norm(G)) > 1e4 || c > 1000
        % Skip to the next line
        fprintf('\n')

        % Display warning
        warning("Could not find a Solution")

        % Save nan data
        data.("Iteration" + c).X0 = nan(size(X0));
        data.("Iteration" + c).X = nan(size(X));
        data.("Iteration" + c).t = nan(size(t));
        data.("Iteration" + c).X0_adjust = nan(size(X0));
        data.("Iteration" + c).flag = false;
        break
    end

    % If we are not moving anywhere
    if norm(errorArray(1) - errorArray(end)) < 0.1 && c > 50 ...
            && norm(G) > 1
        % Skip to the next line
        fprintf('\n')

        % Display warning
        warning("Could not find a Solution")

        % Save nan data
        data.("Iteration" + c).X0 = nan(size(X0));
        data.("Iteration" + c).X = nan(size(X));
        data.("Iteration" + c).t = nan(size(t));
        data.("Iteration" + c).X0_adjust = nan(size(X0));
        data.("Iteration" + c).flag = false;
        break
    end

    % Save Relavent Data
    data.("Iteration" + c).X0 = X0;
    data.("Iteration" + c).X = X;
    data.("Iteration" + c).t = t;
    data.("Iteration" + c).flag = true;

    % Finite Difference
    delPj = 1e-8;
    delP = [[delPj;0;0;0],[0;delPj;0;0],[0;0;delPj;0],[0;0;0;delPj]];
    dGdP = nan(4);
    for idx = 1:length(delP)
        delX0 = X0 + [0;0;0;0;delP(:,idx)];
        [~,dX] = ode113(@(t,X) NondimenThreeBodyProblemEOM(X,mu),...
            tspan,delX0,opts);
        dG = Xf- transpose(dX(end,1:4));
        dGdP(:,idx) = (dG - G) ./  delPj;
    end

    % Update adjoint
    P_0 = P_0 - xi.*(dGdP \ G);
    X0 = [InitalPos;P_0];

    % Save adjustments
    data.("Iteration" + c).Error = abs(norm(G));

    % Delete prev display
    if c > 1
        fprintf(repmat('\b', 1, secondlen+firstlen))
    end

    % Display information
    firstlen = fprintf("Iteration " + c + " Error = %.9f\n",abs(norm(G)));
    secondlen = fprintf("   New P0 = [%.5g, %.5g, %.5g, %.5g]",P_0);
end
% Skip to the next line
fprintf('\n')

% Save number of iterations
data.Iterations = c;

% Display shooting is done
if data.("Iteration" + c).flag
    disp("####################### " + namestr +...
        " Shooting Successful #######################")
else
    disp("####################### " + namestr +...
        " Shooting Failed #######################")
end