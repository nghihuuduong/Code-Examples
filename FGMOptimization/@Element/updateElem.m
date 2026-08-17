function updateElem(obj, defAxis, rotation)
%   This function updates the deformed configuration of the given Element object

%   update the beam axis
obj.elemDefAxis = defAxis;

obj.elemDefAxisDer1 = nrbderiv(obj.elemDefAxis);

%   update the cross-sectional rotation
obj.elemRotation = rotation;

obj.elemRotationDer1 = nrbderiv(obj.elemRotation);

end

