%   This script is a test of 2 circular arches
clear;  clc;

%   specify the geometry
%   radius
R = 2;
%   thickness
h = 0.2;
%   width
b = 0.1;

%   specify the geometry for frequency fitness (Tungsten and Copper)
%   Young's modulus
E1 = 4e11;
E2 = 1.1e11;
%   Poisson's ratio
nu1 = 0.28;
nu2 = 0.34;
%   mass density
rho1 = 19300;
rho2 = 8960;

%   determine the NURBS representation of the beam axis
iniAxis = nrbcirc(R, [0, 0, 0], 0, pi/2);

iniAxis = nrbdegelev(iniAxis, 3);

numElem = 15;

knotIns = linspace(0, 1, numElem + 1);

knotIns(1) = [];

knotIns(end) = [];

iniAxis = nrbkntins(iniAxis, knotIns);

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
volumeFraction = nrb4surf([0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 0]);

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

% patch.getPatchMatVolume(1)

%   spcify the relevent input for the optimizers
%   fitness function
fitnessFunc = @CircularArchComplianceFitness;

% fitnessFunc = @CircularArchFrequencyFitness;

%   number of particles
numParticle = 30;
%   number of variables
numCtrlU = volumeFraction.number(1);

numCtrlV = volumeFraction.number(2);

numCtrl = numCtrlU*numCtrlV;

if mod(numCtrlV, 2) == 0
    numVar = 0.5*numCtrlU*numCtrlV;
else
    numVar = 0.5*numCtrlU*(numCtrlV + 1);
end

%   number of run
numRun = 1;
%   number of iteration
numIter = 200;
%   lower bound
lowerBound = zeros(numVar, 1);
%   upper bound
upperBound = ones(numVar, 1);

%   determine the optimal
tic

%   parameters
para = [0.5, 2, 2];

[location, fitness, convergence] = optimizer_pso(fitnessFunc, numVar, numParticle, numRun, numIter, para, lowerBound, upperBound, patch);

toc

%   plot the optimal material distributation
%   compliance
%   R/H = 1/10, volume ratio 35%
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\CircularArch\CircularArch_Compliance_RH110_20ControlPointAxis_36ControlPointVolume_VolumeRatio35.mat');
%   R/H = 1/10, volume ratio 50%
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\CircularArch\CircularArch_Compliance_RH110_20ControlPointAxis_36ControlPointVolume_VolumeRatio50.mat');
%   R/H = 1/10, volume ratio 75%
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\CircularArch\CircularArch_Compliance_RH110_20ControlPointAxis_36ControlPointVolume_VolumeRatio75.mat');

%   frequency
%   R/H = 1/10, frequency 1
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\CircularArch\CircularArch_Frequency_RH110_20ControlPointAxis_36ControlPointVolume_Frequency1.mat');
%   R/H = 1/10, frequency 2
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\CircularArch\CircularArch_Frequency_RH110_20ControlPointAxis_36ControlPointVolume_Frequency2.mat');
%   R/H = 1/10, frequency 3
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\CircularArch\CircularArch_Frequency_RH110_20ControlPointAxis_36ControlPointVolume_Frequency3.mat')

run = 1;

%   arrange the volume fraction coefficients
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

%   plot the patch object
patch.plotPatch('IniConfig', 'VolumeFraction', gcf, 'Reset');

%   plot the convergence
plot (convergence(1,2:numIter,run),convergence(2,2:numIter,run),'r'); 
hold on
plot (convergence(1,2:numIter,run),convergence(3,2:numIter,run),'b'); 
xlabel('Iteration Number');
ylabel('Fitness'); 
