function [s] = bspbasisfunder(u, axis)
%   Nghi. H. D., modified on May 22th, 2021.
%   determine the degree
p = axis.order - 1;

%   determine the knot vector
knot = axis.knots;

%   determine the number of basis functions
numBasisFun = axis.number;

%   find span
span = findspan(numBasisFun - 1, p, u, knot);

%   determine the first derivative values of b-spline basis funcions
s = basisfunder(span, p, u, knot, 1);

%   extract the first deravative vector of the Bspline basis functions
s = s(:,2,:);

end  