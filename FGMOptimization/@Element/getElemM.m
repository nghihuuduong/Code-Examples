function [s] = getElemM(obj)
%   This function returns the mass matrix of the given Element object

%   determine the range of parametric coordinates
rangeParaVar = obj.elemRangeParaVar;

%   determine the number of Gauss points
numGauss = obj.elemIniAxis.order;

%   determine the Gauss points and associated weights
[GP, w] = GaussPoints(numGauss, rangeParaVar(1), rangeParaVar(2));

%   determine the mass matrix
s = zeros(obj.elemNumOfDOF, obj.elemNumOfDOF);

for i = 1:1:numGauss
    %   determine the first derivattive of the initial beam axis with respect to the knot variable
    [~, iniAxisDer1] = nrbdeval(obj.elemIniAxis, obj.elemIniAxisDer1, GP(i));
    
    Length = norm(iniAxisDer1);
    
    %   determine the matrix Y
    Y = obj.getElemMatrixY(GP(i));
    
    %   determine the matrix H
    H = obj.getElemMatrixH(GP(i));
    
    %   determine the mass matrix
    s = s + w(i)*H'*Y*H*Length;
end

end

