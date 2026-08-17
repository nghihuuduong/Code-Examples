function [s, c] = DoubleCircularArchFrequencyFitness(location, patchObject)
%   This function returns the fitness value of a circular arch

%   determine the number of control points of the volume fraction along the parametric directions
numCtrlU = patchObject{1}.patchVolumeFraction.number(1) + patchObject{2}.patchVolumeFraction.number(1)-1;

numCtrlV = patchObject{1}.patchVolumeFraction.number(2);

%   arrange the volume fraction coefficients
location = location';

volumeFractionCoefs1 = [];

volumeFractionCoefs2 = [];
   
if mod(numCtrlV, 2) == 0
    for i = 1:1:numCtrlV/2
        
        volumeFractionCoefs1 = cat(1, volumeFractionCoefs1, location(((i - 1)*numCtrlU+1):((2*i-1)*numCtrlU+1)/2));
        
        volumeFractionCoefs2 = cat(1, volumeFractionCoefs2, location(((2*i-1)*numCtrlU+1)/2:i*numCtrlU));
    end
    
    for i = 1:1:(numCtrlV/2)
        
        volumeFractionCoefs1(numCtrlV/2 + i, :) = volumeFractionCoefs1(numCtrlV/2 +1 - i, :);
        
        volumeFractionCoefs2(numCtrlV/2 + i, :) = volumeFractionCoefs2(numCtrlV/2 +1 - i, :);
    end
else
    for i = 1:1:(numCltrV/2 + 0.5)
        
        volumeFractionCoefs1 = cat(1, volumeFractionCoefs1, location(((i - 1)*numCtrlU+1):((2*i-1)*numCtrlU+1)/2));
        
        volumeFractionCoefs2 = cat(1, volumeFractionCoefs2, location(((2*i-1)*numCtrlU+1)/2:i*numCtrlU));
    end
    
    for i = 1:1:(numCtrlV/2 - 0.5)
        
        volumeFractionCoefs1(numCtrlV/2 + 0.5 + i, :) = volumeFractionCoefs1(numCtrlV/2 + 0.5 - i, :);
        
        volumeFractionCoefs2(numCtrlV/2 + 0.5 + i, :) = volumeFractionCoefs2(numCtrlV/2 + 0.5 - i, :);
    end
end

%   set the new volume fraction coefficients to the patch object
patchObject{1}.setPatchVolumeFraction(volumeFractionCoefs1);

patchObject{2}.setPatchVolumeFraction(volumeFractionCoefs2);

%   determine the number of DOFs
numDOF = patchObject{1}.getPatchNumOfDOF + patchObject{2}.getPatchNumOfDOF -3;

%   specify the boundary array for C-C
% boundArray = [1, 2, 3, numDOF-2, numDOF-1, numDOF];

% %   specify the boundary array for S-S
boundArray = [1, 2, numDOF-1];

% %   clamped-support (C-S)
% boundArray = [1, 2, 3, numDOF - 1];

% %   clamped-free (C-F)
% boundArray = [1, 2, 3];

%   determine the free DOFs
freeDOF = 1:1:numDOF;

freeDOF(boundArray) = [];

% determine the array of connectivities of the arches
connectArray1 = 1:1:(patchObject{1}.getPatchNumOfDOF);

connectArray2 =(patchObject{1}.getPatchNumOfDOF-2):1:numDOF;

%   determine the stiffness matrix K
K1 = patchObject{1}.getPatchK;

K2 = patchObject{2}.getPatchK;

K = zeros(numDOF, numDOF);

K(connectArray1,connectArray1)= K(connectArray1,connectArray1) + K1;

K(connectArray2,connectArray2)= K(connectArray2,connectArray2) + K2;

%   determine the mass matrix
M1 = patchObject{1}.getPatchM;

M2 = patchObject{2}.getPatchM;

M = zeros(numDOF, numDOF);

M(connectArray1,connectArray1)= M(connectArray1,connectArray1) + M1;

M(connectArray2,connectArray2)= M(connectArray2,connectArray2) + M2;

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
c = 2*pi/naturalCircleFrequencies(1);

s = 2*pi/naturalCircleFrequencies(1);

end