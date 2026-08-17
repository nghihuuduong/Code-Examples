function plotPatchStressDistribution(obj, config, coorSystem, stressComponent, fig, reset)
%   This function plots the stress distribution of the patch

%   reset the figure
if strcmpi(reset, 'Reset')
    clf('reset');
else
    hold on;
end

%   plot the stress distribution of the elements
for i = 1:1:obj.patchNumElem
    obj.patchElemArray{i}.plotElemStressDistribution(config, coorSystem, stressComponent, fig);
end

%   finalize the figure
% title(strcat(config, {' - '}, coorSystem, {' stress component '}, stressComponent));

shading interp;
    
axis tight equal;

view([0, 90]);

axis off;

grid off;

colormap default;

bar = colorbar;

bar.FontName = 'Times New Roman';

bar.FontSize = 42;

% set(bar, 'ylim', [0, 6e4]);

hold off;

end

