function [s] = getElemNumOfDOF(obj)
%   This function returns the number of DOF of given Element object

if isempty(obj.elemNumOfDOF)
    obj.elemNumOfDOF = 3*obj.elemIniConfig.order;
end

s = obj.elemNumOfDOF;

end

