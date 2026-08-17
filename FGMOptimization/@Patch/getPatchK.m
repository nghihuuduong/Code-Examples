function [s] = getPatchK(obj)
%   This function returns the tangential stiffness matrix of the given Patch object

%   determine the number of elements
numElem = obj.patchNumElem;

s = zeros(obj.patchNumOfDOF, obj.patchNumOfDOF);

for i = 1:1:numElem
    %   determine the connectivity array of the current element
    elemConnectArray = obj.patchElemArray{i}.getElemConnectArray;
    
    %   determine the tangential stiffness matrix of the current element
    elemK = obj.patchElemArray{i}.getElemK;
    
    %   assemble the tangential stiffness matrix of the current element
    s(elemConnectArray, elemConnectArray) = s(elemConnectArray, elemConnectArray) + elemK;
end

end

