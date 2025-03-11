function exportcolorbar(cRange, SAVEPATH, colorMap)
narginchk(2, 3);

if nargin < 3
    colorMap = 'jet';
end

fig = figure("WindowState", "maximized");
ax = mSubplot(fig, 1, 1, 1, 0.6, "shape", "square-min");
cb = mColorbar(ax);
clim(ax, cRange);
colormap(colorMap);
set(ax, "Visible", "off");
exportgraphics(ax, SAVEPATH, "BackgroundColor", "none", "Resolution", 600);
close(fig);
return;
end