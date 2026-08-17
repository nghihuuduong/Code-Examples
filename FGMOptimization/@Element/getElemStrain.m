function [s] = getElemStrain(obj, u)
%   This function returns the strain at the parametric point of the given Element object

%   determine the first ans second derivatives of the initial beam axis with respect to the knot variable
[~, iniAxisDer1, iniAxisDer2] = nrbdeval(obj.elemIniAxis, obj.elemIniAxisDer1, obj.elemIniAxisDer2, u);

iniAxisDer1(3) = [];

iniAxisDer2(3) = [];

Length = norm(iniAxisDer1);

%   determine the first derivative of the deformed beam axis with respect to the knot variable
[~, defAxisDer1] = nrbdeval(obj.elemDefAxis, obj.elemDefAxisDer1, u);

defAxisDer1(3) = [];

%   determine the unit tangent vectors and its derivative with respect to the arc-length variale
A1 = iniAxisDer1/Length;

A1Der1 = iniAxisDer2/Length^2 - iniAxisDer1'*iniAxisDer2*iniAxisDer1/Length^4;

%   determine the director vector in the refernence configuration
A2 = [0, -1; 1, 0]*A1;

A2Der1 = [0, -1; 1, 0]*A1Der1;

%   determine the cross-sectional roration and it derivatives
[rotation, rotationDer1] = nrbdeval(obj.elemRotation, obj.elemRotationDer1, u);

rotation = rotation(1);

rotationDer1 = rotationDer1(1)/Length;

%   determine the first derivative of the displacement with respect to the arc-length variable
dispDer1 = (defAxisDer1 - iniAxisDer1)/Length;

%   determine strain measurements
s = zeros(3, 1);

s(1) = A1'*dispDer1;

s(2) = A2'*dispDer1 + A1'*[0, -1; 1, 0]*A2*rotation;

s(3) = A2Der1'*dispDer1 + A1'*[0, -1; 1, 0]*A2Der1*rotation + A1'*[0, -1; 1, 0]*A2*rotationDer1;

end

