function [s] = getPatchM(obj)
%   This function returns the mass matrix of the given Patch object

%   determine the number of elements
numElem = obj.patchNumElem;

s = zeros(obj.patchNumOfDOF, obj.patchNumOfDOF);

for i = 1:1:numElem
    %   determine the connectivity array of the current element
    elemConnectArray = obj.patchElemArray{i}.getElemConnectArray;
    
    %   determine the internal force vector of the current element
    elemM = obj.patchElemArray{i}.getElemM;
    
    %   assmble the internal force vector of the current element
    s(elemConnectArray, elemConnectArray) = s(elemConnectArray, elemConnectArray) + elemM;
end

end

