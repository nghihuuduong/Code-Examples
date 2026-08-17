function [s] = getElemTransformationMatrix(obj, u)
%   This function returns the transformation matrix between the local Cartesian and non-Cartesian coordinate systems

%   determine the unit tangent vector and director vector of the cross-section
[~, iniAxisDer1] = nrbdeval(obj.elemIniAxis, obj.elemIniAxisDer1, u);

iniAxisDer1(3) = [];

A1 = iniAxisDer1/norm(iniAxisDer1);

A2 = obj.getElemDirector(u);

A2 = A2(:, 1);

%   determine the local Cartesian coordinate system
E1 = -[0, -1; 1, 0]*A2;

E2 = A2;

%   determine the matrix of coefficients for transformation between the local Cartesian and non-Cartesian coordinate system
s = zeros(2, 2);

s(1, 1) = (A1'*E1)*(A1'*E1);        s(1, 2) = (A1'*E1)*(A2'*E1);

s(2, 1) = (A1'*E1)*(A1'*E2);        s(2, 2) = (A1'*E1)*(A2'*E2);

end

