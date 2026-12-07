function [x, y] = geoLL2XY(lat, lon, origin)
% GEOLL2XY - Geographic (lat, lon in degrees) -> local Cartesian (km).
% Spherical azimuthal-equidistant projection centred on origin = [lat0 lon0]:
%   x = East (km), y = North (km).
% Distances measured from the origin are exact; no UTM zones, valid across the
% antimeridian and at any latitude. Needs no toolbox.
%
% Distortion of distances between OTHER points grows with the distance c from
% the origin as ~ c^2/6 (about 0.4% at 1000 km, 1.6% at 2000 km).
    lat0 = origin(1);  lon0 = origin(2);
    dlon = lon - lon0;                     % any wrapping is fine (trig only)

    sphi = sind(lat);   cphi = cosd(lat);
    s0   = sind(lat0);  c0   = cosd(lat0);

    xg   = cphi .* sind(dlon);
    yg   = c0 .* sphi - s0 .* cphi .* cosd(dlon);
    cosc = s0 .* sphi + c0 .* cphi .* cosd(dlon);

    s = hypot(xg, yg);                     % sin(c)
    c = atan2(s, cosc);                    % angular distance, well conditioned
    k = ones(size(s));
    nz = s > 1e-12;
    k(nz) = c(nz) ./ s(nz);
    k(s <= 1e-12 & cosc < 0) = NaN;        % antipode: projection undefined

    R = geoEarthRadiusKm();
    x = R .* k .* xg;
    y = R .* k .* yg;
end
