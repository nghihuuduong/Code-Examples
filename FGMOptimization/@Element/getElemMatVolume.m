function [matVolume, volume] = getElemMatVolume(obj, matIndex)
%   This function returns the volume ratio of the material specified by the matIndex

%   determine the range of parametric coordinates
rangeParaVar = obj.elemRangeParaVar;

%   specify the number of Gauss points along the beam axis
numGaussAxis = obj.elemIniAxis.order;

%   determine the Gauss points along the beam axis
[GPAxis, wAxis] = GaussPoints(numGaussAxis, rangeParaVar(1), rangeParaVar(2));

%   specify the number of Gauss points along the thickness
numGaussThickness = 10;

%   determine the volume ratio
matVolume = 0;

volume = 0;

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
        
        %   determine the effective volume
        if matIndex == 1
            V = V1;
        elseif matIndex == 2
            V = 1 - V1;
        end
        
        %   determine the numerator and denominator
        matVolume = matVolume + width*wAxis(i)*wThickness(j)*V*Length;
        
        volume = volume + width*wAxis(i)*wThickness(j)*Length;
    end
end

end

