function [s] = getPatchWeight(obj)
%   This function returns the weight of the given Patch object

%   determine the number of elements
numElem = obj.patchNumElem;

s = 0;

for i = 1:1:numElem
    s = s + obj.patchElemArray{i}.getElemWeight;
end

end