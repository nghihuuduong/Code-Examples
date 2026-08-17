function [s] = getElemMatrixY(obj, u)
%   This function returns the matrix Y of the given Element object

%   determine the director vector in the reference configuration
Director = obj.getElemIniDirector(u);

A2 = Director(:, 1);

%   determine the rotation matrix of 90 degree
rotation90Deg = [0, -1; 1, 0];

%   determine the dimensions of the cross-section
thickness = nrbeval(obj.elemThickness, u);

thickness = thickness(2);

width = nrbeval(obj.elemWidth, u);

width = width(2);

%   determine the mass density of materials
massDen1 = obj.elemMassDenMat1;

massDen2 = obj.elemMassDenMat2;

%   determine the Gauss points along the thickness
numGaussThickness = 10;

[GP, w] = GaussPoints(numGaussThickness, -0.5*thickness, 0.5*thickness);

%   determine the matrix Y
rhoA = 0;

rhoH = 0;

rhoI = 0;

for i = 1:1:numGaussThickness
    %   determine the volume fraction of the first material
    V1 = nrbeval(obj.elemVolumeFraction, {u, (GP(i) + 0.5*thickness)/thickness});
    
    V1 = V1(3);
    
    %   determine the effective mass density
    massDen = V1*massDen1 + (1 - V1)*massDen2;
    
    rhoA = rhoA + w(i)*width*massDen;
    
    rhoH = rhoH + w(i)*width*massDen*GP(i);
    
    rhoI = rhoI + w(i)*width*massDen*GP(i)^2;
end

%   determine the matrix Y
s = zeros(3, 3);

s(1:2, :) = [rhoA*eye(2, 2), rhoH*rotation90Deg*A2];

s(3, :) = [-A2'*rotation90Deg*rhoH, rhoI];

end