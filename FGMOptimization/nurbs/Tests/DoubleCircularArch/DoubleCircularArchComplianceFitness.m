function [s, c] = DoubleCircularArchComplianceFitness(location, patchObject)
%	D. Vo, Feb 5th, 2019
%   This function returns the fitness value for compliance of a circular arch

%   determine the number of control points of the volume fraction along the parametric directions
numCtrlU = patchObject{1}.patchVolumeFraction.number(1) + patchObject{2}.patchVolumeFraction.number(1)-1;

numCtrlV = patchObject{1}.patchVolumeFraction.number(2);

%   arrange the volume fraction coefficients for patch 1 and patch 2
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

%   set the new volume fraction coefficients to the patch objects
patchObject{1}.setPatchVolumeFraction(volumeFractionCoefs1);

patchObject{2}.setPatchVolumeFraction(volumeFractionCoefs2);

%   specify the upper limit of the volume ratio
volumeRatioUpperLimit = 0.75;

%   determine the number of DOFs
numDOF = patchObject{1}.getPatchNumOfDOF + patchObject{2}.getPatchNumOfDOF -3;

%   specify the boundary array for C-C
boundArray = [1, 2, 3, numDOF-2, numDOF-1, numDOF];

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


%   determine the force vector
F = zeros(numDOF, 1);

F((numDOF + 1)/2) = -1000000;

%   determine the solution
sol = zeros(numDOF, 1);

sol(freeDOF) = K(freeDOF, freeDOF)\F(freeDOF);

%   determine the volume ratio of the first material
volumeRatio1 = patchObject{1}.getPatchMatVolume(1);

volumeRatio2 = patchObject{2}.getPatchMatVolume(1);

volumeRatio = (volumeRatio1 + volumeRatio2)/2;

%   determine the compliance value
c = sol'*K*sol;
    
%   determine the fitness value
if volumeRatio <= volumeRatioUpperLimit
    s = sol'*K*sol;
else
    s = sol'*K*sol + 10^100*(volumeRatio - volumeRatioUpperLimit)^2;
end

end