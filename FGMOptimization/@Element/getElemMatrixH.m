function [s] = getElemMatrixH(obj, u)
%   This function returns the matrix H relates the continous displacements and discrete unknowns

%   determine the non-zero NURBS basis functions
basisFun = nrbbasisfun(u, obj.elemIniAxis);

%   determine the number of control points of the Element
numCtrl = obj.elemIniAxis.order;

%   determine the matrix H
s = zeros(3, 3*numCtrl);

for i = 1:1:numCtrl
    index = (3*i - 2):(3*i);
    
    s(:, index) = eye(3, 3)*basisFun(i);
end

end

