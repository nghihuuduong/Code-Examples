classdef Element < handle
    %   This class creates a template for objects of the Element class
    
    properties (SetAccess = protected)
        %   element index
        elemIndex = [];
        %   element number of DOFs
        elemNumOfDOF = [];
        %   element Young's modulus
        elemYoungMat1 = [];
        elemYoungMat2 = [];
        %   element Poisson's ratio
        elemPoissonMat1 = [];
        elemPoissonMat2 = [];
        %   element mass density
        elemMassDenMat1 = [];
        elemMassDenMat2 = [];
        %   NURBS representation of the initial beam axis
        elemIniAxis = {};
        elemIniAxisDer1 = {};
        elemIniAxisDer2 = {};
        %   NURBS representation of the deformed beam axis
        elemDefAxis = {};
        elemDefAxisDer1 = {};
        %   NURBS representation of the cross-sectional rotation
        elemRotation = {};
        elemRotationDer1 = {};
        %   NURBS representation of the thickness
        elemThickness = {};
        elemThicknessDer1 = {};
        %   NURBS representation of the width
        elemWidth = {};
        %   NURBS representation of the volume fracture distribution
        elemVolumeFraction = {};
        %   element range of parametric coordinates
        elemRangeParaVar = [];
        %   element connectivity array
        elemConnectArray = [];
        %   element distributed load
        elemDistributedLoad = [];
    end
    
    %   constructor
    methods
        function obj = Element(varargin)
            if length(varargin) < 11
                error('Not enough input parameter');
            end
            
            %   assign input data
            %   element index
            obj.elemIndex = varargin{1};
            
            %   element geometry
            %   initial beam axis
            obj.elemIniAxis = varargin{2};
            %   deformed beam axis
            obj.elemDefAxis = varargin{2};
            %   thickness
            obj.elemThickness = varargin{3};
            %   width
            obj.elemWidth = varargin{4};
            
            %   element material properties
            %   Young's modulus
            obj.elemYoungMat1 = varargin{5};
            obj.elemYoungMat2 = varargin{6};
            %   Poisson's ratio
            obj.elemPoissonMat1 = varargin{7};
            obj.elemPoissonMat2 = varargin{8};
            %   mass density
            obj.elemMassDenMat1 = varargin{9};
            obj.elemMassDenMat2 = varargin{10};
            
            %   element volume fraction distribution
            obj.elemVolumeFraction = varargin{11};
            
            %   element distributed load
            if length(varargin) <= 11
                obj.elemDistributedLoad = zeros(3, 1);
            else
                obj.elemDistributedLoad = varargin{12};
            end
            
            %   determine the NURBS representation of the first derivatives
            [obj.elemIniAxisDer1, obj.elemIniAxisDer2] = nrbderiv(obj.elemIniAxis);
            
            obj.elemDefAxisDer1 = nrbderiv(obj.elemDefAxis);
            
            obj.elemThicknessDer1 = nrbderiv(obj.elemThickness);
            
            %   determine the NURBS representation of the cross-sectional rotation
            obj.elemRotation = obj.elemIniAxis;
            
            obj.elemRotation.coefs(1:3, :) = zeros(3, obj.elemIniAxis.number);
            
            obj.elemRotationDer1 = nrbderiv(obj.elemRotation);
            
            %   determine the number of DOFs
            obj.elemNumOfDOF = 3*obj.elemIniAxis.order;
            
            %   determine the range of parametric coordinates and connectivity array
            obj.setElemRangeParaVar;
            
            obj.setElemConnectArray;
        end
    end
    
    %   ordinary functions
    methods
        setElemRangeParaVar(obj);
        setElemConnectArray(obj);
        updateElem(obj, defAxis, rotation);
        plotElem(obj, config, quantity, fig);
        
        setElemVolumeFraction(obj, volumeFraction);
        
        s = getElemRangeParaVar(obj);
        s = getElemConnectArray(obj);
        s = getElemNumOfDOF(obj);
        
        s = getElemIniDirector(obj, u);
        s = getElemDefDirector(obj, u);
        
        s = getElemTransformationMatrix(obj, u);
        
        s = getElemStrain(obj, u);
        s = getElemMatrixD(obj, u);
        s = getElemStress(obj, u);
        
        s = getElemMatrixY(obj, u);
        s = getElemMatrixH(obj, u);
        s = getElemMatrixB(obj, u);
        
        s = getElemK(obj);
        s = getElemF(obj);
        s = getElemM(obj);

        s = getElemWeight(obj);
        [matVolume, volume] = getElemMatVolume(obj, matIndex);
    end
end

