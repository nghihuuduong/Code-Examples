classdef Element < handle
    % N.H.Duong, Sep 03, 2021. This class create the templte of Element Objects  
    properties (SetAccess = protected)
        % element index
        elemIndex = [];
        % number of DOFs
        elemNumDOF = [];
        % Young's modulus
        elemYoung = [];
        % Poisson's ratio
        elemPoisson = [];
        % shear coefficient
        shearCoef = [];
        % Bézier representation of the intial beam axis
        elemIniAxis = {};
        elemIniAxisDer1 = {};
        % Bézier representation of the intial beam axis
        elemDefAxis = {};
        elemDefAxisDer1 = {};
        % Bézier representation of the cross-sectional rotation
        elemCrossRot = {};
        elemCrossRotDer1 = {};
        % cross-sectional height
        elemHeight = [];
        % cross-sectional width
        elemWidth = [];
        % length of the element
        elemLength = [];
        % distributed loads
        elemDistributedLoad = [];
        % cross-section type
        elemCrossSection = '';
        % solution array
        elemSolutionArrayGlobal = [];
        elemSolutionArrayLocal = [];
        % transformatrion matrix between local and global coordinate system
        elemCoorTransformation = [];
        % transformation matrix of kinematic unknowns from local to global coordinate system
        elemKinUnknownTransformation = [];
    end
    
    % constructor
    methods
        function obj = Element(varargin)
            %   element index
            obj.elemIndex = varargin{1};           
            %   initial beam axis
            obj.elemIniAxis = varargin{2};
            obj.elemIniAxisDer1 = nrbderiv(obj.elemIniAxis);
            %   deformed beam axis
            obj.elemDefAxis = varargin{2};
            obj.elemDefAxisDer1 = nrbderiv(obj.elemDefAxis);
            %   cross-sectional height
            obj.elemHeight = varargin{3};
            %   cross-sectional width
            obj.elemWidth = varargin{4};   
            %   Young's modulus
            obj.elemYoung = varargin{5};
            %   Poisson's ratio
            obj.elemPoisson = varargin{6};           
            %   distributed loads
            obj.elemDistributedLoad = varargin{7};
            %   cross section type
            if length(varargin) <= 7
                obj.elemCrossSection = 'RECTANGLE';
            else
                obj.elemCrossSection = varargin{8};
            end     
            %   shear coefficient
            if strcmpi(obj.elemCrossSection, 'RECTANGLE')
                obj.shearCoef = 5/6;
            elseif strcmpi(obj.elemCrossSection, 'CIRCLE')
                obj.shearCoef = 1;
            end
            
            %   NURBS representation of the cross-sectional rotation
            obj.elemCrossRot = obj.elemIniAxis;
            obj.elemCrossRot.coefs(1:3, :) = 0;
            obj.elemCrossRotDer1 = nrbderiv(obj.elemCrossRot);
            
            %   number of DOFs
            obj.elemNumDOF = 16;
            
            %%
            %   unit tangent vector of the beam axis
            controlPoint = obj.elemDefAxis.coefs(1:2, :)./obj.elemDefAxis.coefs(4, :);
            
            %   tangent vector
            tangent = (controlPoint(:, 2) - controlPoint(:, 1))/norm(controlPoint(:, 2) - controlPoint(:, 1));
            
            %   length of the beam element
            obj.elemLength = norm(controlPoint(:, 4) - controlPoint(:, 1));
            
            %    transformation matrix from local to global coordinate system
            obj.elemCoorTransformation = zeros(2, 2);
            obj.elemCoorTransformation = [tangent(1), tangent(2); -tangent(2), tangent(1)];
            %%
            %    transformation matrix of kinematic unknowns from local to global coordinate system
            obj.elemKinUnknownTransformation = eye(obj.elemNumDOF, obj.elemNumDOF);
            obj.elemKinUnknownTransformation(1:2, 1:2) = obj.elemCoorTransformation;
            obj.elemKinUnknownTransformation(5:6, 5:6) = obj.elemCoorTransformation;
            obj.elemKinUnknownTransformation(9:10, 9:10) = obj.elemCoorTransformation;
            obj.elemKinUnknownTransformation(13:14, 13:14) = obj.elemCoorTransformation;
            
            %   initialize the solution array
            obj.elemSolutionArrayGlobal = zeros(obj.elemNumDOF, 1);
            
            index = [1, 5, 9, 13];
            obj.elemSolutionArrayGlobal(index) = (obj.elemDefAxis.coefs(1, :)./obj.elemDefAxis.coefs(4, :))';            
            obj.elemSolutionArrayGlobal(index + 1) = (obj.elemDefAxis.coefs(2, :)./obj.elemDefAxis.coefs(4, :))';            
            obj.elemSolutionArrayGlobal(index + 2) = (obj.elemCrossRot.coefs(1, :)./obj.elemCrossRot.coefs(4, :))';            
            obj.elemSolutionArrayGlobal(index + 3) = obj.elemDefAxis.coefs(4, :)';
            
            %   initialize the solution array in the local coordinate system
            obj.elemSolutionArrayLocal = obj.elemKinUnknownTransformation*obj.elemSolutionArrayGlobal;
        end
    end
    
    % ordinary funtions
    methods
        updateElem(obj, solutionArray);
        setElemDistributedLoad(obj, distributedLoad);

        s = getElemIF(obj);
        s = getElemEF(obj);
        s = getElemK(obj);
        s = getElemStrain(obj, X);
    end
    % static functions
    methods (Static)
        s = numericIF(varargin);
        s = numericEF(varargin);
        s = numericK(varargin);   
        s = numericStrain(varargin);
    end
end