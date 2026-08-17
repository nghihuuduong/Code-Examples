function setPatchVolumeFraction(obj, volumeFractionCoefs)
%   This function sets the volume fraction of the given Patch object

numCtrlV = obj.patchVolumeFraction.number(2);

for i = 1:1:numCtrlV
    obj.patchVolumeFraction.coefs(3, :, i) = volumeFractionCoefs(i, :);
end

%   determine the number of elements
numElem = obj.patchNumElem;

for i = 1:1:numElem
    obj.patchElemArray{i}.setElemVolumeFraction(obj.patchVolumeFraction);
end

end