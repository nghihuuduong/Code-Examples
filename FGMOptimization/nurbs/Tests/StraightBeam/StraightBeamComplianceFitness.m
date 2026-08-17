function [s, c] = StraightBeamComplianceFitness(location, patchObject)
%	D. Vo, Feb 3rd, 2020
%   This function returns the fitness value of a straigth beam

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

%   specify the upper limit of the volume ratio
volumeRatioUpperLimit = 0.75;

%   determine the number of DOFs
numDOF = patchObject.getPatchNumOfDOF;

%   specify the boundary array

% %   simply supported (S-S)
% boundArray = [1, 2, numDOF - 1];

% %   clamped-clamped (C-C)
% boundArray = [1, 2, 3, numDOF - 2, numDOF - 1, numDOF];

% %   clamped-free (C-F)
% boundArray = [1, 2, 3];

%   clamped-support (C-S)
boundArray = [1, 2, 3, numDOF - 1];

%   determine the free DOFs
freeDOF = 1:numDOF;

freeDOF(boundArray) = [];

%   determine the stiffness matrix
K = patchObject.getPatchK;

%   determine the force vector
F = patchObject.getPatchF;

%   determine the solution
sol = zeros(numDOF, 1);

sol(freeDOF) = K(freeDOF, freeDOF)\F(freeDOF);

%   determine the volume ratio of the first material
volumeRatio = patchObject.getPatchMatVolume(1);

%   determine the compliance value
    c = sol'*K*sol;
%   determine the fitness value
if volumeRatio <= volumeRatioUpperLimit
    s = sol'*K*sol;
else
    s = sol'*K*sol + 10^100*(volumeRatio - volumeRatioUpperLimit)^2;
end

end

