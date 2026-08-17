function [s] = getPatchF(obj)
%   This function returns the distributed force vector of the given Patch object

%   determine the number of element
numElem = obj.patchNumElem;

%   determine the distributed force vector of the current Patch object
s = zeros(obj.patchNumOfDOF, 1);

for i = 1:1:numElem
    %   determine the connectivity array of the current element
    elemConnectArray = obj.patchElemArray{i}.getElemConnectArray;
    
    %   determine the tangential stiffness matrix of the current element
    elemF = obj.patchElemArray{i}.getElemF;
    
    %   assemble the distributed force vector of the current element
    s(elemConnectArray, 1) = s(elemConnectArray, 1) + elemF;
end

end

