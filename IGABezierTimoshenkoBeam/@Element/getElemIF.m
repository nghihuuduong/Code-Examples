function [s] = getElemIF(obj)
    % N. H. Duong, Sep 3, 2021. This cript returns the internal force vector
    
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

    %   internal force vector
    s = zeros(obj.elemNumDOF, 1);

    for i = 1:1:numGauss
        %   internal force vector at the Gauss point
        IFTmp = Element.numericIF(A, I, E, nu, kappa, obj.elemLength, elemSolArrayLocal, GP(i));

        %   internal force vector
        s = s + GW(i)*IFTmp;    
    end
    
    s = obj.elemKinUnknownTransformation'*s;
end