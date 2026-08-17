function [s] = getElemMatrixB(obj, u)
%   This function returns the matrix B of the given Element object

%   determine the number of non-zero basis functions at the given parametric point
numCtrl = obj.elemIniAxis.order;

%   determine the first and second derivatives of the initial beam axis with respect to the knot variable
[~, iniAxisDer1, iniAxisDer2] = nrbdeval(obj.elemIniAxis, obj.elemIniAxisDer1, obj.elemIniAxisDer2, u);

iniAxisDer1(3) = [];

iniAxisDer2(3) = [];

Length = norm(iniAxisDer1);

%   determine the unit tangent vectors and its derivative with respect to the arc-length variale
A1 = iniAxisDer1/Length;

A1Der1 = iniAxisDer2/Length^2 - iniAxisDer1'*iniAxisDer2*iniAxisDer1/Length^4;

%   determine the rotation matrix of 90 degree
rotMatrix = [0, -1; 1, 0];

%   determine the director vector in the refernence configuration
A2 = rotMatrix*A1;

A2Der1 = rotMatrix*A1Der1;

%   determine the non-zero basis functions
basisFun = nrbbasisfun(u, obj.elemIniAxis);

%   determine the first derivatives with respect to the knot variable of the non-zero basis functions
basisFunDer1Knot = nrbbasisfunder(u, obj.elemIniAxis);

%   determine the first derivatives with respect to the arc-length variable of the non-zero basis functions
basisFunDer1 = basisFunDer1Knot/Length;

%   determine the matrix B
s = [];

for i = 1:1:numCtrl
    Bi = zeros(3, 3);
    
    Bi(1, :) = [basisFunDer1(i)*A1', 0];
    
    Bi(2, :) = [basisFunDer1(i)*A2', basisFun(i)*A1'*rotMatrix*A2];
    
    Bi(3, :) = [basisFunDer1(i)*A2Der1', basisFunDer1(i)*A1'*rotMatrix*A2Der1 + basisFunDer1(i)*A1'*rotMatrix*A2];
    
    s = cat(2, s, Bi);
end

end

