function [s] = getElemStress(obj, u)
%   This function returns the stress vector at the given parametric point

%   determine the strain vector
strain = obj.getElemStrain(u);

%   determine the moduli matrix
D = obj.getElemMatrixD(u);

%   determine the stress vector
s = D*strain;

end

