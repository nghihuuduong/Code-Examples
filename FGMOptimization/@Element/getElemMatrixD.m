function [s] = getElemMatrixD(obj, u)
%   This function returns the moduli matrix

%   determine the unit tangent vector of the reference beam axis
[~, iniAxisDer1] = nrbdeval(obj.elemIniAxis, obj.elemIniAxisDer1, u);

iniAxisDer1(3) = [];

Length = norm(iniAxisDer1);

A1 = iniAxisDer1/Length;

%   determine the director vector in the reference configuration
Director = obj.getElemIniDirector(u);

A2 = Director(:, 1);

%   determine the dimensions of the cross-section
thickness = nrbeval(obj.elemThickness, u);

thickness = thickness(2);

width = nrbeval(obj.elemWidth, u);

width = width(2);

%   determine Young's modulus and Poisson's ratio of the materials
E1 = obj.elemYoungMat1;

nu1 = obj.elemPoissonMat1;

E2 = obj.elemYoungMat2;

nu2 = obj.elemPoissonMat2;

%   determine the Gauss points along the thickness
numGaussThickness = 10;

[GP, w] = GaussPoints(numGaussThickness, -0.5*thickness, 0.5*thickness);

%   determine the moduli matrix
EA = 0;

EH = 0;

EI = 0;

CA = 0;

CH = 0;

GA = 0;

for i = 1:1:numGaussThickness
    %   determine the volume fraction of the first material
    V1 = nrbeval(obj.elemVolumeFraction, {u, (GP(i) + 0.5*thickness)/thickness});
    
    V1 = V1(3);
    
    %   determine effective Young's modulus
    E = V1*E1 + (1 - V1)*E2;
    
    %   determine effective Poisson's ratio
    nu = V1*nu1 + (1 - V1)*nu2;
    
    %   determine the effective shear modulus
    G = E/(2*(1 + nu));
    
    %   determine the coefficient C
    C = -(A1'*A2)*(E - 2*G);
    
    EA = EA + w(i)*width*E;
    
    EH = EH + w(i)*width*E*GP(i);
    
    EI = EI + w(i)*width*E*GP(i)^2;
    
    CA = CA + w(i)*width*C;
    
    CH = CH + w(i)*width*C*GP(i);
    
    GA = GA + w(i)*width*G;
end

%   determine the moduli matrix
s = zeros(3, 3);

s(1, 1) = EA;       s(1, 2) = 0;        s(1, 3) = EH;

s(2, 1) = CA;       s(2, 2) = GA;       s(2, 3) = CH;

s(3, 1) = EH;       s(3, 2) = 0;        s(3, 3) = EI;

end

