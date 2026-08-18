function [s] = getElemEF(obj)
    % N. H. Duong, Sep 3, 2021. This cript returns the external applied load
    
    %   distributed loads in the global coordinate system
    distributedLoadGlobal = obj.elemDistributedLoad;%%%???

    %   distributed loads in the local coordinate system
    distributedLoadLocal = obj.elemCoorTransformation*distributedLoadGlobal(1:2);
    distributedLoadLocal(3) = distributedLoadGlobal(3);

    %   element solution array
    elemSolArrayLocal = obj.elemSolutionArrayLocal;

    %   Gauss points and associated weights
    numGauss = 4;
    [GP, GW] = GaussPoints(numGauss, 0, obj.elemLength);

    %   external force vector
    s = zeros(obj.elemNumDOF, 1);

    for i = 1:1:numGauss
        %   external force vector at the Gauss point
        EFTmp = Element.numericEF(distributedLoadLocal(1), distributedLoadLocal(2), distributedLoadLocal(3), obj.elemLength, elemSolArrayLocal, GP(i));

        %   internal force vector
        s = s + GW(i)*EFTmp;    
    end
    
    s = obj.elemKinUnknownTransformation'*s;
end