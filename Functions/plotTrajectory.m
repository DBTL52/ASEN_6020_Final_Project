function plotTrajectory(x,y,dx,dy,time,u,mu,L,figSave,figPop)
    figure()
    plot(x,y,DisplayName="Trajectory")
    hold on
    quiver(x,y,u(:,1),u(:,2),DisplayName="Control Vector")
    EarthX = -mu;
    MoonX = 1-mu;
    scatter(EarthX,0,DisplayName="Earth")
    scatter(MoonX,0,DisplayName="Moon")
    scatter(L(1),L(2))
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
    
    figure()
    tiledlayout(2,2)
    nexttile
    plot(time,dx)
    subtitle("dx")
    nexttile
    plot(time,dy)
    subtitle("dy")
    nexttile
    plot(time,u(:,1))
    subtitle("ux")
    nexttile
    plot(time,u(:,2))
    subtitle("uy")
    
    
    % Show plot in figure pop-up
    if figPop == 0; set(gcf,'Visible','off'); end
    % Save figure
    if figSave == 1
        figName = get(gcf,"Name");
        saveas(gcf, pwd + "\Figures\" + figName + ".png")
    end
end