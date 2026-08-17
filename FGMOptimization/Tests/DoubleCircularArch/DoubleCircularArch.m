%   This script is a test of a double circular arch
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
iniAxis1 = nrbcirc(R, [0, 0, 0], 0, pi/2);
iniAxis2 = nrbcirc(R, [0, 0, 0], pi/2, pi);

iniAxis1 = nrbdegelev(iniAxis1, 3);
iniAxis2 = nrbdegelev(iniAxis2, 3);

numElem = 15;

knotIns = linspace(0, 1, numElem + 1);

knotIns(1) = [];

knotIns(end) = [];

iniAxis1 = nrbkntins(iniAxis1, knotIns);
iniAxis2 = nrbkntins(iniAxis2, knotIns);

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

volumeFraction1 = nrbkntins(volumeFraction, {kntInsU, kntInsV});

volumeFraction2 = nrbkntins(volumeFraction, {kntInsU, kntInsV});

%   declare the patch
patch1 = Patch(1, iniAxis1, thickness, width, E1, E2, nu1, nu2, rho1, rho2, volumeFraction1, zeros(3, 1));

patch2 = Patch(2, iniAxis2, thickness, width, E1, E2, nu1, nu2, rho1, rho2, volumeFraction2, zeros(3, 1));

patch = {patch1, patch2};

%   spcify the relevent input for the optimizers
%   fitness function
% fitnessFunc = @DoubleCircularArchComplianceFitness;
fitnessFunc = @DoubleCircularArchFrequencyFitness;

%   number of particles
numParticle = 30;
%   number of variables
numCtrlU = volumeFraction1.number(1) + volumeFraction2.number(1) - 1;

numCtrlV = volumeFraction1.number(2);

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

locationTmp = location(:, run)';

%   arrange the volume fraction coefficients for patch 1 and patch 2
volumeFractionCoefs1 = [];

volumeFractionCoefs2 = [];

if mod(numCtrlV, 2) == 0
    for i = 1:1:numCtrlV/2
        
        volumeFractionCoefs1 = cat(1, volumeFractionCoefs1, locationTmp(((i - 1)*numCtrlU+1):((2*i-1)*numCtrlU+1)/2));
        
        volumeFractionCoefs2 = cat(1, volumeFractionCoefs2, locationTmp(((2*i-1)*numCtrlU+1)/2:i*numCtrlU));
    end
    
    for i = 1:1:(numCtrlV/2)
        
        volumeFractionCoefs1(numCtrlV/2 + i, :) = volumeFractionCoefs1(numCtrlV/2 +1 - i, :);
        
        volumeFractionCoefs2(numCtrlV/2 + i, :) = volumeFractionCoefs2(numCtrlV/2 +1 - i, :);
    end
else
    for i = 1:1:(numCltrV/2 + 0.5)
        
        volumeFractionCoefs1 = cat(1, volumeFractionCoefs1, locationTmp(((i - 1)*numCtrlU+1):((2*i-1)*numCtrlU+1)/2));
        
        volumeFractionCoefs2 = cat(1, volumeFractionCoefs2, locationTmp(((2*i-1)*numCtrlU+1)/2:i*numCtrlU));
    end
    
    for i = 1:1:(numCtrlV/2 - 0.5)
        
        volumeFractionCoefs1(numCtrlV/2 + 0.5 + i, :) = volumeFractionCoefs1(numCtrlV/2 + 0.5 - i, :);
        
        volumeFractionCoefs2(numCtrlV/2 + 0.5 + i, :) = volumeFractionCoefs2(numCtrlV/2 + 0.5 - i, :);
    end
end

%   set the volume fraction coefficients to the patch object
patch{1}.setPatchVolumeFraction(volumeFractionCoefs1);

patch{2}.setPatchVolumeFraction(volumeFractionCoefs2);

%   plot the patch object
patch{1}.plotPatch('IniConfig', 'VolumeFraction', gcf, 'Reset');

patch{2}.plotPatch('IniConfig', 'VolumeFraction', gcf, 'None');

%   plot the convergence
hold on

plot (convergence(1,1:numIter,run),convergence(2,1:numIter,run),'r'); 

plot (convergence(1,1:numIter,run),convergence(3,1:numIter,run),'b'); 

xlabel('Iteration Number');

ylabel('Fitness'); 
