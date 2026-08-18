function [s] = getElemStrain(obj, X)
    % N. H. Duong, Sep 3, 2021. This cript returns the generalized strain vector at a certain point in the beam axis
    %   element solution array
    elemSolArrayLocal = obj.elemSolutionArrayLocal;

    %   generalized strain
    s = Element.numericStrain(obj.elemLength, elemSolArrayLocal, X);
end