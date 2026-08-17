function plotElem(obj, config, quantity, fig)
%   This function plots the continuum configurations of the element

%   determine the beam axis
iniAxis = obj.elemIniAxis;

defAxis = obj.elemDefAxis;

if strcmpi(config, 'INICONFIG')
    beamAxis = iniAxis;
elseif strcmpi(config, 'DEFCONFIG')
    beamAxis = defAxis;
end

%   determine the volume fraction distribution of the material 1
volumeFraction = obj.elemVolumeFraction;

%   determine the material properties
%   Young's modulus
E1 = obj.elemYoungMat1;

E2 = obj.elemYoungMat2;

%   Poisson's ratio
nu1 = obj.elemPoissonMat1;

nu2 = obj.elemPoissonMat2;

%   mass density
massDen1 = obj.elemMassDenMat1;

massDen2 = obj.elemMassDenMat2;

%   determine the number of parametric points
numParaPointAxis = 101;

numParaPointThickness = 101;

%   determine the parametric point along the beam axis
paraPointAxis = linspace(obj.elemRangeParaVar(1), obj.elemRangeParaVar(2), numParaPointAxis);

%   determine the physical location of the parametric point
solidPoint = zeros(3, numParaPointThickness, numParaPointAxis);

for i = 1:1:numParaPointAxis
    %   determine the parametric point along the thickness
    thickness = nrbeval(obj.elemThickness, paraPointAxis(i));
    
    thickness = thickness(2);
    
    paraPointThickness = linspace(-0.5*thickness, 0.5*thickness, numParaPointThickness);
    
    %   determine the point on the beam axis
    pointAxis = nrbeval(beamAxis, paraPointAxis(i));
    
    pointAxis(3) = [];
    
    %   determine the displacement vector of the point on the beam axis
    dispAxis = nrbeval(defAxis, paraPointAxis(i)) - nrbeval(iniAxis, paraPointAxis(i));
    
    dispAxis(3) = [];
    
    %   determine the director vector of the cross-section
    Director = obj.getElemIniDirector(paraPointAxis(i));
    
    director = obj.getElemDefDirector(paraPointAxis(i));
    
    A2 = Director(:, 1);
    
    a2 = director(:, 1);
    
    if strcmpi(config, 'INICONFIG')
        crossDirector = A2;
    elseif strcmpi(config, 'DEFCONFIG')
        crossDirector = a2;
    end
    
    %   determine the point on the cross-section
    for j = 1:1:numParaPointThickness
        %   determine the beam configuration
        solidPoint(1:2, j, i) = pointAxis + paraPointThickness(j)*crossDirector;
        
        %   determine the value of the interested quantity at a generic point
        if strcmpi(quantity(1:4), 'DISP')
            %   determine the displacement at the generic point
            dispVector = dispAxis + paraPointThickness(j)*(a2 - A2);
        
            if strcmpi(quantity, 'DISPX')
                solidPoint(3, j, i) = dispVector(1);
            elseif strcmpi(quantity, 'DISPY')
                solidPoint(3, j, i) = dispVector(2);
            elseif strcmpi(quantity, 'DISPTOTAL')
                solidPoint(3, j, i) = norm(dispVector);
            end
        else
            %   determine the volume fraction of the material 1 at the generic point
            V1 = nrbeval(volumeFraction, {paraPointAxis(i), (paraPointThickness(j) + 0.5*thickness)/thickness});
            
            V1 = V1(3);
            
            if strcmpi(quantity, 'VOLUMEFRACTION')
                solidPoint(3, j, i) = V1;
            elseif strcmpi(quantity, 'YOUNG')
                solidPoint(3, j, i) = V1*E1 + (1 - V1)*E2;
            elseif strcmpi(quantity, 'POISSON')
                solidPoint(3, j, i) = V1*nu1 + (1 - V1)*nu2;
            elseif strcmpi(quantity, 'MASSDEN')
                solidPoint(3, j, i) = V1*massDen1 + (1 - V1)*massDen2;
            end
        end
    end
end

%   plot the element
figure(fig);

hold on;

surf(squeeze(solidPoint(1, :, :)), squeeze(solidPoint(2, :, :)), squeeze(solidPoint(3, :, :)));

hold off;

end

