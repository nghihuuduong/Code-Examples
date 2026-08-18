function [s] = bspbasisfunder2(u, axis)
%   Nghi. H. D., modified on May 22th, 2021.

% Determine the degree
p       = axis.order - 1;

% Determine the knot vector
knot    = axis.knots;

% Determine number of control points
numCtrl = axis.number;

% Find span
span    = findspan(numCtrl - 1, p, u, knot);

% Determine the first derivative values of b-spline basis funcions
s = basisfunder(span, p, u, knot, 2);

%   extract the second deravative vector of the Bspline basis functions
s = s(:,3,:);

end  

