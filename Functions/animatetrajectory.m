function animatetrajectory(x,y,ux,uy)

% Colors
rgb = orderedcolors("gem12");

figure()
h = animatedline;
for k = 1:length(x)
    clearpoints(h)
    addpoints(h,x(k),y(k))
    hold on
    quiver(x(k),y(k),ux(k),uy(k),Color=rgb(3,:))
    hold off
    drawnow limitrate
end