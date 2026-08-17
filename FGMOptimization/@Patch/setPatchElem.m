function setPatchElem(obj)
%   This function sets element array of the given Patch object

%   determine the number of elements
numElem = obj.patchNumElem;

%   initialize the element array
obj.patchElemArray = cell(1, numElem);

for i = 1:1:numElem
    obj.patchElemArray{i} = Element(i, obj.patchIniAxis, obj.patchThickness, obj.patchWidth, obj.patchYoungMat1, obj.patchYoungMat2, obj.patchPoissonMat1, obj.patchPoissonMat2, obj.patchMassDenMat1, obj.patchMassDenMat2, obj.patchVolumeFraction, obj.patchDistributedForce);
end

end