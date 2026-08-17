function [s] = getElemK(obj)
%   This function returns the stiffness matrix of the given Element object

%   determine the range of parametric coordinates
rangeParaVar = obj.elemRangeParaVar;

%   determine the number of Gauss points
numGauss = obj.elemIniAxis.order;

%   determine the Gauss points and associated weights
[GP, w] = GaussPoints(numGauss, rangeParaVar(1), rangeParaVar(2));

%   determine the stiffness matrix
s = zeros(obj.elemNumOfDOF, obj.elemNumOfDOF);

for i = 1:1:numGauss
    %   determine the first derivative of the initial beam axis with respect to the knot variable
    [~, iniAxisDer1] = nrbdeval(obj.elemIniAxis, obj.elemIniAxisDer1, GP(i));
    
    Length = norm(iniAxisDer1);
    
    %   determine the matrix B
    B = obj.getElemMatrixB(GP(i));
    
    %   determine the matrix D
    D = obj.getElemMatrixD(GP(i));
    
    %   determine the stiffness matrix
    s = s + w(i)*B'*D*B*Length;
end

end

