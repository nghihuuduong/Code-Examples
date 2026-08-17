function [Buu, Buv, Bvv] = nrbbasisfunder2(points, srf)
%	D. Vo, Apr 8th, 2018
%   NRBBASISFUNDER2: NURBS basis function second derivatives
%   Note: this function so far is only valid for NURBS surface
%
%   Calling sequence:
%
%   [Buu, Buv, Bvv] = nrbbasisfunder2({u, v}, srf)
%
%   Input:
%
%   u   : parametric coordinates along u direction
%   v   : parametric coordinates along v direction
%   srf : NURBS surface
%
%   Output:
%
%   Buu : basis function second derivatives wrt direction u
%         size(Buu) = [npnts, prod(srf.order)]
%   Buv : basis function second derivatives wrt direction u and v
%         size(Buv) = [npnts, prod(srf.order)]
%   Bvv : basis function second derivatives wrt direction v
%         size(Bvv) = [npnts, prod(srf.order)]

if length(srf.number) == 1
    %   determine the parametric points along u and v direction
    u = points;

    %   determine the indices of non-vanishing basis function
    numBasis = nrbnumbasisfun(u, srf) + 1;

    %   determine the basis function second derivatives
    Buu = [];

    Buv = [];

    Bvv = [];

    for i = 1:1:numel(numBasis)
        %  re-define the control points of NURBS curve
        srf.coefs(1:3, :) = zeros(3, srf.number);

        srf.coefs(1, numBasis(i)) = srf.coefs(4, numBasis(i));

        %   determine the NURBS structure represent the first and second derivatives
        [srf_der1, srf_der2] = nrbderiv(srf);

        [~, ~, hess] = nrbdeval(srf, srf_der1, srf_der2, u);

        Buu = cat(2, Buu, hess);
    end

    Buu(2:3, :) = [];
    
elseif length(srf.number) == 2
    %   determine the parametric points along u and v direction
    u = points{1};

    v = points{2};

    %   determine the indices of non-vanishing basis function
    numBasis = nrbnumbasisfun({u, v}, srf);

    %   determine the basis function second derivatives
    Buu = [];

    Buv = [];

    Bvv = [];

    for i = 1:1:numel(numBasis)
        %  re-define the control points of NURBS surface
        srf.coefs(1:3, :, :) = zeros(3, srf.number(1), srf.number(2));

        srf.coefs = reshape(srf.coefs, 4, prod(srf.number));

        srf.coefs(1, numBasis(i)) = srf.coefs(4, numBasis(i));

        srf.coefs = reshape(srf.coefs, 4, srf.number(1), srf.number(2));

        %   determine the NURBS structure represent the first and second derivatives
        [srf_der1, srf_der2] = nrbderiv(srf);

        [~, ~, hess] = nrbdeval(srf, srf_der1, srf_der2, {u, v});

        Buu = cat(2, Buu, hess{1, 1});

        Buv = cat(2, Buv, hess{1, 2});

        Bvv = cat(2, Bvv, hess{2, 2});
    end

    Buu(2:3, :) = [];

    Buv(2:3, :) = [];

    Bvv(2:3, :) = [];
end

end

