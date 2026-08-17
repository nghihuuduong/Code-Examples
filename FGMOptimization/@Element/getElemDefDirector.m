function [s] = getElemDefDirector(obj, u)
%   This function returns the director vector and it derivative in the current configuration

%   determine the tangent vector of the beam axis in the reference configuration
[~, iniAxisDer1] = nrbdeval(obj.elemIniAxis, obj.elemIniAxisDer1, u);

Length = norm(iniAxisDer1);

%   determine the director vector in the reference configuration
Director = obj.getElemIniDirector(u);

%   determine the cross-sectional roration and it derivatives
[rotation, rotationDer1] = nrbdeval(obj.elemRotation, obj.elemRotationDer1, u);

rotation = rotation(1);

rotationDer1 = rotationDer1(1)/Length;

%   determine the director vector and it derivative in the current configuration
s(:, 1) = [cos(rotation), -sin(rotation); sin(rotation), cos(rotation)]*Director(:, 1);

s(:, 2) = [0, -1; 1, 0]*s(:, 1)*rotationDer1 + [cos(rotation), -sin(rotation); sin(rotation), cos(rotation)]*Director(:, 2);

end

