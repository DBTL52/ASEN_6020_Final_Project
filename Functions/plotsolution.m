function plotsolution(dataStruct,L4,L5,mu,figSave,figPop)
    
    % Get information
    X0_names = fieldnames(dataStruct);

    % Get Earth and Moon Data
    EarthX = -mu;
    MoonX = 1-mu;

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
            
            % Plot Solution
            figure(Name=string(X0_names{idx}) + "_" + string(sol_names{jdx}))
            tiles = tiledlayout(3,3);
            nexttile
            plot(t,x)
            subtitle("$x$",Interpreter="latex")

            nexttile
            plot(t,y)
            subtitle("$y$",Interpreter="latex")
            
            nexttile
            text(0,0.5,"U Max = " + string(umax),...
                "HorizontalAlignment","center")
            hold on
            text(0,0,"X_0 = " + X0_names{idx},...
                "HorizontalAlignment","center")
            text(0,1,"t_f = " + string(t(end)),...
                "HorizontalAlignment","center")
            hold off
            ax = gca;
            ax.Visible = 'off'; % Hide axes to show only text

            nexttile(6)
            plot(t,dx)
            subtitle("$dx$",Interpreter="latex")

            nexttile(9)
            plot(t,dy)
            subtitle("$dy$",Interpreter="latex")

            nexttile(4,[2 2])
            plot(x,y,DisplayName="Trajectory")
            hold on
            scatter(x(1),y(1),36,"green","filled","o",DisplayName="Start")
            scatter(x(end),y(end),36,"red","filled","o",DisplayName="End")

            quiver(x,y,u(:,1),u(:,2),DisplayName="$\vec{u}$")

            scatter(EarthX,0,36,"blue","filled",DisplayName="Earth")
            scatter(MoonX,0,36,"black","filled",DisplayName="Moon")
            scatter(L4(1),L4(2),36,"cyan","filled",DisplayName="L4")
            scatter(L5(1),L5(2),36,"cyan","filled",DisplayName="L5")
            hold off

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