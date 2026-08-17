classdef Patch < handle
    %   This class creates a template of Patch objects
    
    properties (SetAccess = protected)
        %   patch index
        patchIndex = [];
        %   patch number of DOFs
        patchNumOfDOF = [];
        %   patch number of elements
        patchNumElem = [];
        %   patch element array
        patchElemArray = {};
        %   Young's modulus
        patchYoungMat1 = [];
        patchYoungMat2 = [];
        %   Poisson's ratio
        patchPoissonMat1 = [];
        patchPoissonMat2 = [];
        %   mass density
        patchMassDenMat1 = [];
        patchMassDenMat2 = [];
        %   NURBS representation of the initial beam axis
        patchIniAxis = {};
        %   NURBS representation of the deformed beam axis
        patchDefAxis = {};
        %   NURBS representation of the cross-sectional rotation
        patchRotation = {};
        %   NURBS representation of the cross-sectional thickness
        patchThickness = {};
        %   NURBS representation of the cross-sectional width
        patchWidth = {};
        %   NURBS representation of the volume fraction
        patchVolumeFraction = {};
        %   patch distributed force
        patchDistributedForce = [];
    end
    
    %   constructor
    methods
        function obj = Patch(varargin)
            %   assign the input data
            %   patch index
            obj.patchIndex = varargin{1};
            
            %   patch geometry
            %   initial beam axis
            obj.patchIniAxis = varargin{2};
            %   deformed beam axis
            obj.patchDefAxis = varargin{2};
            %   thickness
            obj.patchThickness = varargin{3};
            %   width
            obj.patchWidth = varargin{4};
            
            %   patch material
            %   Young's modulus
            obj.patchYoungMat1 = varargin{5};
            obj.patchYoungMat2 = varargin{6};
            %   Poisson's ratio
            obj.patchPoissonMat1 = varargin{7};
            obj.patchPoissonMat2 = varargin{8};
            %   mass density
            obj.patchMassDenMat1 = varargin{9};
            obj.patchMassDenMat2 = varargin{10};
            
            %   patch volume fraction distributation
            obj.patchVolumeFraction = varargin{11};
            
            %   patch distributed force
            if length(varargin) <= 11
                obj.patchDistributedForce = [0, 0, 0]';
            else
                obj.patchDistributedForce = varargin{12};
            end
            
            %   determine the NURBS representation of the cross-sectional rotations
            obj.patchRotation = obj.patchIniAxis;
            
            obj.patchRotation.coefs(1:3, :) = zeros(3, obj.patchIniAxis.number);
            
            %   determine the number of elements
            obj.patchNumElem = numel(unique(obj.patchIniAxis.knots)) - 1;
            
            %   determine the number of DOFs
            obj.patchNumOfDOF = 3*obj.patchIniAxis.number;
            
            %   set patch element array
            obj.setPatchElem;
        end
    end
    
    %   ordinary functions
    methods
        setPatchElem(obj);
        updatePatch(obj, solutionArray);
        plotPatch(obj, config, quantity, fig, reset);
        plotPatchStressDistribution(obj, config, coorSystem, stressComponent, fig, reset);
        
        setPatchVolumeFraction(obj, volumeFractionCoefs);
        
        [iniAxis, defAxis] = getPatchAxis(obj);
        s = getPatchRotation(obj);
        s = getPatchNumElem(obj);
        s = getPatchNumOfDOF(obj);
        
        s = getPatchM(obj);
        s = getPatchK(obj);
        s = getPatchF(obj);
        
        [z, stress] = getPatchStressDistribution(obj, coorSystem, u);
        s = getPatchStrain(obj, u);
        s = getPatchStress(obj, u);
        
        s = getPatchWeight(obj);
        s = getPatchMatVolume(obj, matIndex);
    end
end

