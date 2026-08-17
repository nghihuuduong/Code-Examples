%   This script is a test of a straight beam
clear;  clc;

%   specify the geometry for compliance fitness (Ceramic and Metal)
L = 2;
h = 0.2;
b = 0.1;

%   Young's modulus
E1 = 3.8e11;
E2 = 7e10;
%   Poisson's ratio
nu1 = 0.3;
nu2 = 0.3;

%   specify the geometry for frequency fitness (Tungsten and Copper)
% L = 0.2;
% h = 0.02;
% b = 1;

%   Young's modulus
% E1 = 4e11;
% E2 = 1.1e11;
% %   Poisson's ratio
% nu1 = 0.28;
% nu2 = 0.34;
%   mass density
rho1 = 19300;
rho2 = 8960;

%   specify the distribution force
p = -10000;

%   determine the NURBS representation of the beam axis
iniAxis = nrbline([0, 0, 0], [L, 0, 0]);

iniAxis = nrbdegelev(iniAxis, 4);

numElem = 15;

kntIns = linspace(0, 1, numElem + 1);

kntIns(1) = [];

kntIns(end) = [];

iniAxis = nrbkntins(iniAxis, kntIns);

%   determine the NURBS representation of the thickness
%   constant
thickness = nrbline([0, h, 0], [L, h, 0]);
%   linearly tapered
% thickness = nrbline([0, h, 0], [L, 0.25*h, 0]);
%   nonlinearly tapered
% coefs = [0, h, 0, 1; L/2, 0.3*h, 0, 1; L, 0.25*h, 0, 1]';
% 
% knots = [0, 0, 0, 1, 1, 1];
% 
% thickness = nrbmak(coefs, knots);

%   determine the NURBS representation of the width
width = nrbline([0, b, 0], [L, b, 0]);

%   determine the NURBS representation of the volume fraction distribution of the first material
volumeFraction = nrb4surf([0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]);

volumeFraction = nrbdegelev(volumeFraction, [1, 1]);

numElemU = 4;

numElemV = 4;

kntInsU = linspace(0, 1, numElemU + 1);

kntInsU(1) = [];

kntInsU(end) = [];

kntInsV = linspace(0, 1, numElemV + 1);

kntInsV(1) = [];

kntInsV(end) = [];

volumeFraction = nrbkntins(volumeFraction, {kntInsU, kntInsV});

%   declare the patch
patch = Patch(1, iniAxis, thickness, width, E1, E2, nu1, nu2, rho1, rho2, volumeFraction, [0, p, 0]');

%   specify the relevant input for the optimizers
%   fitness function
fitnessFunc = @StraightBeamComplianceFitness;
%   number of particle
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

%   determine the optimal solutions
tic

para = [0.5, 2, 2];

[location, fitness, convergence] = optimizer_pso(fitnessFunc, numVar, numParticle, numRun, numIter, para, lowerBound, upperBound, patch);
% [location, convergence] = optimizer_de(fitnessFunc, numVar, numParticle, numRun, numIter, para, lowerBound, upperBound);
toc



%   plot the optimal material distribution
%   simply supported, L/H = 10, volume ratio 35%
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_SimplySupported_LH110_20ControlPointAxis_36ControlPointVolume_VolumeRatio35.mat');
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_SimplySupported_LH110_36ControlPointVolume_VolumeRatio35_Reference.mat');

%   simply supported, L/H = 10, volume ratio 50%
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_SimplySupported_LH110_20ControlPointAxis_36ControlPointVolume_VolumeRatio50.mat');
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_SimplySupported_LH110_36ControlPointVolume_VolumeRatio50_Reference.mat');

%   simply supported, L/H = 10, volume ratio 75%
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_SimplySupported_LH110_20ControlPointAxis_36ControlPointVolume_VolumeRatio75.mat');
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_SimplySupported_LH110_36ControlPointVolume_VolumeRatio75_Reference.mat');

%   clamped-clamped, L/H = 10, volume ratio 35%
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_ClampedClamped_LH110_20ControlPointAxis_36ControlPointVolume_VolumeRatio35.mat');
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_ClampedClamped_LH110_36ControlPointVolume_VolumeRatio35_Reference.mat');

%   clamped-clamped, L/H = 10, volume ratio 50%
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_ClampedClamped_LH110_20ControlPointAxis_36ControlPointVolume_VolumeRatio50.mat');
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_ClampedClamped_LH110_36ControlPointVolume_VolumeRatio50_Reference.mat');

%   clamped-clamped, L/H = 10, volume ratio 75%
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_ClampedClamped_LH10_20ControlPointAxis_36ControlPointVolume_VolumeRatio75.mat');
% load('D:\OneDrive\Thesis Vo\PhD\IGABeam\08.2DIGAFGMCurvedBeamOptimization\MATLABCodes\Tests\StraightBeam\StraightBeam_ClampedClamped_LH110_36ControlPointVolume_VolumeRatio75_Reference.mat');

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
plot (convergence(1,2:numIter,run),convergence(2,2:numIter,run),'b');

hold on

plot (convergence(1,2:numIter,run),convergence(3,2:numIter,run),'r');

xlabel('Iteration Number');

ylabel('Compliance (Nm)'); 

%   determine the fitness value
fitness = fitnessFunc(location(:, run), patch);