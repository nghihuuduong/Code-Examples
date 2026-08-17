function [s] = getElemWeight(obj)
%   This function return the weight of the given Element object

%   determine the range of parametric coordinates
rangeParaVar = obj.elemRangeParaVar;

%   specify the number of Gauss points along the beam axis
numGaussAxis = obj.elemIniAxis.order;

%   determine the Gauss points along the beam axis
[GPAxis, wAxis] = GaussPoints(numGaussAxis, rangeParaVar(1), rangeParaVar(2));

%   specify the number of Gauss points along the thickness
numGaussThickness = 10;

%   determine the mass density of the materials
massDen1 = obj.elemMassDenMat1;

massDen2 = obj.elemMassDenMat2;

%   determine the weight
s = 0;

for i = 1:1:numGaussAxis
    %   determine the dimensions of the cross-section
    thickness = nrbeval(obj.elemThickness, GPAxis(i));
    
    thickness = thickness(2);
    
    width = nrbeval(obj.elemWidth, GPAxis(i));
    
    width = width(2);
    
    %   determine the first derivative of the initial beam axis with respect to the knot variable
    [~, iniAxisDer1] = nrbdeval(obj.elemIniAxis, obj.elemIniAxisDer1, GPAxis(i));
    
    Length = norm(iniAxisDer1);
    
    %   determine the Gauss points along the thickness
    [GPThickness, wThickness] = GaussPoints(numGaussThickness, -0.5*thickness, 0.5*thickness);
    
    for j = 1:1:numGaussThickness
        %   determine the volume fraction of the first material
        V1 = nrbeval(obj.elemVolumeFraction, {GPAxis(i), (GPThickness(j) + 0.5*thickness)/thickness});
        
        V1 = V1(3);
        
        %   determine the effective mass density
        massDen = V1*massDen1 + (1 - V1)*massDen2;
        
        %   determine the weight
        s = s + width*wAxis(i)*wThickness(j)*massDen*Length;
    end
    
end

end

