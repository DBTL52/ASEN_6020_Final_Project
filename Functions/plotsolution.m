function plotsolution(dataStruct,L4,L5,mu,figSave,figPop,fSize,name)
    
    % Get information
    X0_names = fieldnames(dataStruct);

    % Get Earth and Moon Data
    EarthX = -mu;
    MoonX = 1-mu;

    % Get colors
    rgbEarth = orderedcolors("earth");
    rgb12 = orderedcolors("gem12");

    % Plot the information
    for idx = 1:length(X0_names)
        % Pull out the information
        X0_num = X0_names{idx}(find(X0_names{idx} == '_'):end);
        current_data = dataStruct.(X0_names{idx});
        sol_names = fieldnames(current_data);

        % Plot each solution
        for jdx = 1:length(sol_names)
            % Pull out current information
            X0 = current_data.(sol_names{jdx}).X0;
            umax = current_data.(sol_names{jdx}).uMax;
            x = current_data.(sol_names{jdx}).X(:,1);
            y = current_data.(sol_names{jdx}).X(:,2);
            dx = current_data.(sol_names{jdx}).X(:,3);
            dy = current_data.(sol_names{jdx}).X(:,4);
            u = current_data.(sol_names{jdx}).u;
            t = current_data.(sol_names{jdx}).t;
            err = current_data.(sol_names{jdx}).err;
            
            % Plot Solution
            figure(Name=...
                string(name+X0_names{idx}) + "_" + string(sol_names{jdx}))
            tiles = tiledlayout(2,3);
            nexttile(2,[2,2])
            plot(x,y,DisplayName="Trajectory")
            hold on
            scatter(x(1),y(1),72,rgb12(5,:),"filled","o",...
                DisplayName="Start")

            quiver(x,y,u(:,1),u(:,2),"k",DisplayName="$\vec{u}$")

            scatter(EarthX,0,108,rgbEarth(4,:),"filled",...
                DisplayName="Earth")
            scatter(MoonX,0,72,rgb12(12,:),"filled",DisplayName="Moon")
            scatter(L4(1),L4(2),72,rgb12(10,:),"filled",...
                "Marker","square",DisplayName="L4")
            scatter(L5(1),L5(2),72,rgb12(10,:),"filled",...
                "Marker","diamond",DisplayName="L5")
            hold off
            legend(Interpreter="latex",Location="eastoutside")
            xlabel("X-Position")
            ylabel("Y-Position")
            grid on

            nexttile
            unorm = vecnorm(u,2,2);
            plot(t,unorm)
            title("$||\vec{u}||$",Interpreter="latex")
            xlabel("Time [s]")
            grid on

            nexttile
            plot(t,cumsum(unorm))
            title("Total $\vec{u}$",Interpreter="latex")
            xlabel("Time [s]")
            grid on

            title(tiles,"Optimal Solution Found")
            subtitle(tiles,"Max Control = " + string(umax) + ...
                " | Final Time = " + ...
                sprintf('%.1f', t(end)/pi) + "$\pi$",...
                Interpreter="latex")
            fontsize(fSize,"points")

            % Show plot in figure pop-up
            if figPop == 0; set(gcf,'Visible','off'); end
            % Save figure
            if figSave == 1
                figName = get(gcf,"Name");
                saveas(gcf, pwd + "\Figures\" + figName + ".png")
            end
        end
    end
    

end