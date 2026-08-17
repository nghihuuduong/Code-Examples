function [s] = getElemIniDirector(obj, u)
%   This function returns the director vectors and their derivatives in the reference configuration

s = zeros(2, 2);

%   determine the first ans second derivatives of the initial beam axis with respect to the knot variable
[~, iniAxisDer1, iniAxisDer2] = nrbdeval(obj.elemIniAxis, obj.elemIniAxisDer1, obj.elemIniAxisDer2, u);

iniAxisDer1(3) = [];

iniAxisDer2(3) = [];

Length = norm(iniAxisDer1);

%   determine the unit tangent vectors and its derivative with respect to the arc-length variale
A1 = iniAxisDer1/Length;

A1Der1 = iniAxisDer2/Length^2 - iniAxisDer1'*iniAxisDer2*iniAxisDer1/Length^4;

%   determine the director vector in the reference configuration
s(:, 1) = [0, -1; 1, 0]*A1;

s(:, 2) = [0, -1; 1, 0]*A1Der1;

% s(:, 1) = [0, 1]';
% 
% s(:, 2) = [0, 0];

end

