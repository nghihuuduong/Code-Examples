function [s] = bspbasisfun(u, axis)
%   Nghi. H. D., modified on May 22th, 2021.
%   determine the degree
p = axis.order - 1;

%   determine the knot vector
knot = axis.knots;

%   determine number of basis functions
numBasisFun = axis.number;

%   find span
span = findspan(numBasisFun - 1, p, u, knot);

%   determine the first derivative values of b-spline basis funcions
s = basisfun(span, u, p, knot);

end