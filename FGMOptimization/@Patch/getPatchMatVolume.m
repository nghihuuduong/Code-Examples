function [s] = getPatchMatVolume(obj, matIndex)
%   This function returns the material volume ratio of the given Patch object

%   determine the number of element
numElem = obj.patchNumElem;

%   determine the volume ratio
matVolume = 0;

volume = 0;

for i = 1:1:numElem
    [matVolumeElem, volumeElem] = obj.patchElemArray{i}.getElemMatVolume(matIndex);
    
    matVolume = matVolume + matVolumeElem;
    
    volume = volume + volumeElem;
end

s = matVolume/volume;

end

