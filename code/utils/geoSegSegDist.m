function d = geoSegSegDist(p1, q1, p2, q2)
% GEOSEGSEGDIST - Minimum distance between pairs of 3D segments (vectorised).
%   p1,q1 : [n x 3] end points of the first segments
%   p2,q2 : [n x 3] end points of the second segments
%   d     : [n x 1] minimum distance between segment p1-q1 and segment p2-q2
% Units are those of the inputs (use ECEF in km). Handles parallel, collinear,
% crossing and zero-length segments (Ericson, Real-Time Collision Detection).
    d1 = q1 - p1;  d2 = q2 - p2;  r = p1 - p2;
    a = max(sum(d1.*d1, 2), 1e-12);
    e = max(sum(d2.*d2, 2), 1e-12);
    f = sum(d2.*r, 2);
    c = sum(d1.*r, 2);
    b = sum(d1.*d2, 2);

    denom = a.*e - b.^2;
    s  = zeros(size(a));
    nz = denom > 1e-9 * a .* e;                       % non-parallel segments
    s(nz) = min(max((b(nz).*f(nz) - c(nz).*e(nz)) ./ denom(nz), 0), 1);

    t  = (b.*s + f) ./ e;
    lo = t < 0;   hi = t > 1;
    t(lo) = 0;    s(lo) = min(max(-c(lo) ./ a(lo), 0), 1);
    t(hi) = 1;    s(hi) = min(max((b(hi) - c(hi)) ./ a(hi), 0), 1);

    d = sqrt(sum(((p1 + s.*d1) - (p2 + t.*d2)).^2, 2));
end
