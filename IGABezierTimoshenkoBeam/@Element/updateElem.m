function updateElem(obj, solutionArrayGlobal)
% N. H. Duong, Sep 3, 2021. This cript returns the tangent stiffness matrix
%   update the solution array in the global coordinate system
obj.elemSolutionArrayGlobal = obj.elemSolutionArrayGlobal + solutionArrayGlobal;

%   solution array in the local coordinate system
solutionArrayLocal = obj.elemKinUnknownTransformation*solutionArrayGlobal;
obj.elemSolutionArrayLocal = obj.elemSolutionArrayLocal + solutionArrayLocal;

%   re-arrange the global solution array
elemSolArrayGlobal = reshape(obj.elemSolutionArrayGlobal, 4, 4);
%   new kinematic unknowns in the global coordinate
newX = elemSolArrayGlobal(1, :);
newY = elemSolArrayGlobal(2, :);
newRot = elemSolArrayGlobal(3, :);
newW = elemSolArrayGlobal(4, :);

% update the NURBS representation of the deformed beam axis for the global coordinate
obj.elemDefAxis.coefs(1, :) = newX.*newW;
obj.elemDefAxis.coefs(2, :) = newY.*newW;
obj.elemDefAxis.coefs(4, :) = newW;

%   update the NURBS representation of the cross-sectional rotation for the global coordinate
obj.elemCrossRot.coefs(1, :) = newRot.*newW;
obj.elemCrossRot.coefs(4, :) = newW;

end