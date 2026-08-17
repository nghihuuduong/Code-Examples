function [s] = getPatchStrain(obj, u)
%   This function returns the generalized strain vector at the given parametric point

%   determine the non-repeated knot vector
knot = unique(obj.patchIniAxis.knots);

%   determine the element index
for i = 1:1:(numel(knot) - 1)
    if (knot(i) <= u) && (u <= knot(i + 1))
        elemIndex = i;
        
        break;
    end
end

%   determine the generalized strain vector
s = obj.patchElemArray{elemIndex}.getElemStrain(u);

end

