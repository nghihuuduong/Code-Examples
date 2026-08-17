function [s] = getElemF(obj)
%   This function returns the force vector of the given Element object

%   determine the distributed load
distributedLoad = obj.elemDistributedLoad;

%   determine the range of parametric coordinates
rangeParaVar = obj.elemRangeParaVar;

%   determine the number of Gauss points
numGauss = obj.elemIniAxis.order;

%   determine the Gauss points and associated weights
[GP, w] = GaussPoints(numGauss, rangeParaVar(1), rangeParaVar(2));

%   determine the load vector
s = zeros(obj.elemNumOfDOF, 1);

for i = 1:1:numGauss
    %   determine the first derivative of the initial beam axis with respect to the knot variable
    [~, iniAxisDer1] = nrbdeval(obj.elemIniAxis, obj.elemIniAxisDer1, GP(i));
    
    Length = norm(iniAxisDer1);
    
    %   determine the matrix H
    H = obj.getElemMatrixH(GP(i));
    
    %   determine the load vector
    s = s + w(i)*H'*distributedLoad*Length;
end

end

