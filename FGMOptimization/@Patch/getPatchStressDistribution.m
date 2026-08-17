function [z, stress] = getPatchStressDistribution(obj, coorSystem, u)
%   This function returns the stress distribution at the given parametric point

%   determine the non-repeated knot vector
knot = unique(obj.patchIniAxis.knots);

%   determine the element index
for i = 1:1:(numel(knot) - 1)
    if (knot(i) <= u) && (u <= knot(i + 1))
        elemIndex = i;
        
        break;
    end
end

%   determine the stress distribution
[z, stress] = obj.patchElemArray{elemIndex}.getElemStressDistribution(coorSystem, u);

end

