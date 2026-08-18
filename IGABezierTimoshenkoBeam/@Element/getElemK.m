function [s] = getElemK(obj)
    % N. H. Duong, Sep 3, 2021. This cript returns the tangent stiffness matrix
    
    %   distributed loads in the global coordinate system
    distributedLoadGlobal = obj.elemDistributedLoad;

    %   distributed loads in the local coordinate system
    distributedLoadLocal = obj.elemCoorTransformation*distributedLoadGlobal(1:2);
    distributedLoadLocal(3) = distributedLoadGlobal(3);
    
    %   cross-sectional area and moment of inertia
    A = obj.elemHeight*obj.elemWidth;
    I = obj.elemWidth*obj.elemHeight^3/12;

    %   material properties
    E = obj.elemYoung;
    nu = obj.elemPoisson;
    kappa = obj.shearCoef;
    
    %   element solution array
    elemSolArrayLocal = obj.elemSolutionArrayLocal;

    %   Gauss points and associated weights
    numGauss = 4;
    [GP, GW] = GaussPoints(numGauss, 0, obj.elemLength);

    %   tangent stiffness matrix
    s = zeros(obj.elemNumDOF, obj.elemNumDOF);

    for i = 1:1:numGauss
        %   tangent stiffness vector at the Gauss point
        KTmp = Element.numericK(A, I, E, nu, kappa, obj.elemLength, distributedLoadLocal(1), distributedLoadLocal(2), distributedLoadLocal(3), elemSolArrayLocal, GP(i));

        %   internal force vector
        s = s + GW(i)*KTmp;    
    end
    
    s = obj.elemKinUnknownTransformation'*s*obj.elemKinUnknownTransformation;
end