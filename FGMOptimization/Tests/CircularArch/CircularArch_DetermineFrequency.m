clear;  clc;

%   specify the geometry
%   radius
R = 2;
%   thickness
h = 0.2;
%   width
b = 0.1;

%   specify the material properties
%   Young's modulus
E1 = 3.8e11;
E2 = 7e10;
%   Poisson's ratio
nu1 = 0.3;
nu2 = 0.3;
%   mass density
rho1 = 19300;
rho2 = 8960;

%   determine the NURBS representation of the beam axis
iniAxis = nrbcirc(R, [0, 0, 0], 0, pi/2);

iniAxis = nrbdegelev(iniAxis, 3);

numElem = 4;

knotIns = linspace(0, 1, numElem + 1);

knotIns(1) = [];

knotIns(end) = [];

iniAxis = nrbkntins(iniAxis, knotIns);
% iniAxis.knots = [0 0 0 0 0 0 0.25 0.25 0.5 0.5 0.5 0.75 0.75 0.75 0.75 1 1 1 1 1 1];

%   determine the NURBS representation of the thickness
%   constant thickness
thickness = nrbline([0, h, 0], [R, h, 0]);
%   linearly tapered thickness
% thickness = nrbline([0, h, 0], [L, 0.25*h, 0]);
%   nonlinearly tapered thickness
% coefs = [0, h, 0, 1; L/2, 0.3*h, 0, 1; L, 0.25*h, 0, 1]';
% 
% knots = [0, 0, 0, 1, 1, 1];
% 
% thickness = nrbmak(coefs, knots);

%   determine the NURBS representation of the width
width = nrbline([0, b, 0], [R, b, 0]);

%   determine the NURBS representation of the volume fraction distribution of the first material
volumeFraction = nrb4surf([0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]);

volumeFraction = nrbdegelev(volumeFraction, [1, 1]);

numSpanU = 4;

numSpanV = 4;

kntInsU = linspace(0, 1, numSpanU + 1);

kntInsU(1) = [];

kntInsU(end) = [];

kntInsV = linspace(0, 1, numSpanV + 1);

kntInsV(1) = [];

kntInsV(end) = [];

volumeFraction = nrbkntins(volumeFraction, {kntInsU, kntInsV});

%   declare the patch
patch = Patch(1, iniAxis, thickness, width, E1, E2, nu1, nu2, rho1, rho2, volumeFraction, zeros(3, 1));

%   determine the number of control points of the volume fraction along the parematric directions
numCtrlU = volumeFraction.number(1);

numCtrlV = volumeFraction.number(2);

%   determine the number of DOFs
numCtrl = iniAxis.number;

numDOF = 3*numCtrl;

%   specify the boundary array
boundArray = [1, 2, 3];

%   determine the free DOFs
freeDOF = 1:1:numDOF;

freeDOF(boundArray) = [];

%   arrange the volume fraction coefficients
%   R/H = 10, frequency 1
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\CircularArch\CircularArch_Frequency_RH110_20ControlPointAxis_36ControlPointVolume_Frequency1.mat');
%   R/H = 10, frequency 2
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\CircularArch\CircularArch_Frequency_RH110_20ControlPointAxis_36ControlPointVolume_Frequency2.mat');
%   R/h = 10, frequency 3
load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\CircularArch\CircularArch_Frequency_RH110_20ControlPointAxis_36ControlPointVolume_Frequency3.mat');

run = 1;

locationTmp = location(:, run)';

volumeFractionCoefs = [];

if mod(numCtrlV, 2) == 0
    for i = 1:1:numCtrlV/2
        volumeFractionCoefs = cat(1, volumeFractionCoefs, locationTmp(((i - 1)*numCtrlU + 1):i*numCtrlU));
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

%   set the volume fraction coefficients to the patch object
patch.setPatchVolumeFraction(volumeFractionCoefs);

%   determine the matrix K
K = patch.getPatchK;

%   determine the matrix M
M = patch.getPatchM;

%   determine the eigenvalues and eigenvectors
[eigenVector, eigenValue] = eig(K(freeDOF, freeDOF), M(freeDOF, freeDOF));

eigenValue = diag(eigenValue);

[eigenValue, sortOrder] = sort(eigenValue);

eigenVectorTmp = eigenVector;

for i = 1:1:size(eigenVector, 2)
    eigenVector(:, i) = eigenVectorTmp(:, sortOrder(i));
end

%   determine the natural circle frequencies
naturalCircleFrequencies = sqrt(eigenValue);

%   determine the natural periods
naturalPeriods = 2*pi./naturalCircleFrequencies;