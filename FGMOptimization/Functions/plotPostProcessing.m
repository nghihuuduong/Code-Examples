function plotPostProcessing(solidPoint, fig)
%   This function plots the given quantities represented in the variable solidPoint

%   clear the existing contents of the given figure object
clf('reset');

%   plot the quantity
figure(fig);

hold on;

surf(squeeze(solidPoint(1, :, :)), squeeze(solidPoint(2, :, :)), squeeze(solidPoint(3, :, :)));

%   finalize the figure
shading interp;
    
axis tight equal;

view([0, 90]);

axis off;

grid off;

colormap default;

colorbar('FontName', 'Times New Roman', 'FontSize', 34);

hold off;

end

