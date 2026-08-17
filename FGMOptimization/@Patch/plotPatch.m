function plotPatch(obj, config, quantity, fig, reset)
%   This function plots the continuum configurations of the patch

%   reset the figure
if strcmpi(reset, 'Reset')
    clf('reset');
else
    hold on;
end

%   plot the elements
for i = 1:1:obj.patchNumElem
    obj.patchElemArray{i}.plotElem(config, quantity, fig);
end

%   finalize the figure
shading interp;
    
axis tight equal;

view([0, 90]);

axis off;

grid off;

% title(strcat(quantity));

if strcmpi(quantity, 'VOLUMEFRACTION')
    colorbar('FontName', 'Times New Roman', 'FontSize', 34, 'ylim', [0, 1]);
elseif strcmpi(quantity, 'YOUNG')
    EMax = max(obj.patchYoungMat1, obj.patchYoungMat2);
    
    EMin = min(obj.patchYoungMat1, obj.patchYoungMat2);
    
    colorbar('FontName', 'Times New Roman', 'FontSize', 34, 'ylim', [EMin, EMax]);
elseif strcmpi(quantity, 'POISSON')
    nuMax = max(obj.patchPoissonMat1, obj.patchPoissonMat2);
    
    nuMin = min(obj.patchPoissonMat1, obj.patchPoissonMat2);
    
    colorbar('FontName', 'Times New Roman', 'FontSize', 34, 'ylim', [nuMin, nuMax]);
elseif strcmpi(quantity, 'MASSDEN')
    massDenMax = max(obj.patchMassDenMat1, obj.patchMassDenMat2);
    
    massDenMin = min(obj.patchMassDenMat1, obj.patchMassDenMat2);
    
    colorbar('FontName', 'Times New Roman', 'FontSize', 34, 'ylim', [massDenMin, massDenMax]);
end

colormap jet;

hold off;

end

