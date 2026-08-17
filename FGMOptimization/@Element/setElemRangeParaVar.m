function setElemRangeParaVar(obj)
%   This function sets the range of parametric coordinates of given Element object

%   determine the element index
index = obj.elemIndex;

range = unique(obj.elemIniAxis.knots);

%   determine the range of parametric coordinates
obj.elemRangeParaVar(1, :) = [range(index), range(index + 1)];

end

