function [s, c] = StraightBeamFrequencyFitness(location, patchObject)
%	D. Vo, Feb 5th, 2019
%   This function returns the fitness value of a circular arch

%   determine the number of control points of the volume fraction along the parametric directions
numCtrlU = patchObject.patchVolumeFraction.number(1);

numCtrlV = patchObject.patchVolumeFraction.number(2);

%   arrange the volume fraction coefficients
location = location';

volumeFractionCoefs = [];

if mod(numCtrlV, 2) == 0
    for i = 1:1:numCtrlV/2
        volumeFractionCoefs = cat(1, volumeFractionCoefs, location(((i - 1)*numCtrlU + 1):i*numCtrlU));
    end
    
    for i = 1:1:(numCtrlV/2)
        volumeFractionCoefs(numCtrlV/2 + i, :) = volumeFractionCoefs(numCtrlV/2 - i + 1, :);
    end
else
    for i = 1:1:(numCltrV/2 + 0.5)
        volumeFractionCoefs = cat(1, volumeFractionCoefs, location(((i - 1)*numCtrlU + 1):i*numCtrlU));
    end
    
    for i = 1:1:(numCtrlV/2 - 0.5)
        volumeFractionCoefs(numCtrlV/2 + 1.5, :) = volumeFractionCoefs(numCtrlV/2 - 0.5 - i + 1, :);
    end
end

%   set the new volume fraction coefficients to the patch object
patchObject.setPatchVolumeFraction(volumeFractionCoefs);

%   determine the number of DOFs
numDOF = patchObject.getPatchNumOfDOF;

%   specify the boundary array

%   simply supported (S-S)
boundArray = [1, 2, numDOF - 1];

% %   clamped-clamped (C-C)
% boundArray = [1, 2, 3, numDOF - 2, numDOF - 1, numDOF];

% %   clamped-free (C-F)
% boundArray = [1, 2, 3];

% %   clamped-support (C-S)
% boundArray = [1, 2, 3, numDOF - 1, numDOF - 2];

%   determine the free DOFs
freeDOF = 1:1:numDOF;

freeDOF(boundArray) = [];

%   determine the stiffness matrix
K = patchObject.getPatchK;

%   determine the mass matrix
M = patchObject.getPatchM;

%   determine the eigenvalues and eigenvectors
[eigenVector, eigenValue] = eig(K(freeDOF, freeDOF), M(freeDOF, freeDOF));

eigenValue = diag(eigenValue);

[eigenValue, sortOrder] = sort(eigenValue);

eigenVectorTmp = eigenVector;

for i = 1:1:size(eigenVector, 2)
    eigenVector(:, i) = eigenVectorTmp(:, sortOrder(i));
end

%   determine the natural frequencies
naturalCircleFrequencies = sqrt(eigenValue);

%   determine the fitness value
c = 2*pi/naturalCircleFrequencies(2);
s = 2*pi/naturalCircleFrequencies(2);

end