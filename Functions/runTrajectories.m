function runTrajectories(L4,L5,X0_array,tend,mu)
%runTrajectories is a function that finds optimal controled trajectories
%   from the given starting points for the given amount of time. This saves
%   the results in a .mat file.
%-----------------------inputs---------------------------------------------
%   L4 - (2,1) - (x,y) location of the L4 point
%   L5 - (2,1) - (x,y) location of the L5 point
%   X0_array - (4,n) - n inital starting states
%   tend - 1D array - The end times wanted to be analised
%   mu - double - mu value for the CR3BP
%-----------------------outputs--------------------------------------------

% Set xi arrray
xi = 0.1:0.1:0.9;

% Set date time string
datestr = char(datetime('now'));
datestr(datestr == ':') = '-';
datestr(datestr == ' ') = '_';
datestr = string(datestr);

% L4---------------------------------------------------------------------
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
                % Save interations
                for intidx = 1:c
                    results.("X0_" + string(x0idx)). ...
                        ("sol_" + solNum).("interation_" + intidx) = ...
                    out.("Iteration" + intidx).X;
                end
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
                error = nan(c,1);
                for idx = 1:c
                    error(idx) = out.("Iteration" + idx).Error;
                end
                results.("X0_" + string(x0idx)).("sol_" + solNum).err = ...
                    error;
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

% Save L4 results
save("Data\L4Results_" + datestr + ".mat","results")

% L5-----------------------------------------------------------------------
% Change X0
for x0idx = 1:size(X0_array,2)
    solNum = 0;
    % Inital conditions
    X0 = X0_array(:,x0idx);
    P_0 = [0;0;-(X0(3:4)./norm(X0(3:4))).*0.01];
    XP0 = [X0;P_0];
    % Final Conditions
    r_f = L5;   v_f = [0;0];
    Xf = [r_f;v_f];
    % Change time
    for timeidx = 1:length(tend)
        % Change tspan
        tspan = linspace(0,tend(timeidx),200);
        % Change xi
        for xiidx = 1:length(xi)
            % Make name string
            namestr = "L5 X0 " + string(x0idx);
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
                    namestr = "L5 X0 " + string(x0idx) + "." + string(pidx);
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
                % Save interations
                for intidx = 1:c
                    results.("X0_" + string(x0idx)). ...
                        ("sol_" + solNum).("interation_" + intidx) = ...
                    out.("Iteration" + intidx).X;
                end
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
                error = nan(c,1);
                for idx = 1:c
                    error(idx) = out.("Iteration" + c).Error;
                end
                results.("X0_" + string(x0idx)).("sol_" + solNum).err = ...
                    error;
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

% Save L5 results
save("Data\L5Results_" + datestr + ".mat","results")