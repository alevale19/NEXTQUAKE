function [lat, lon] = geoXY2LL(x, y, origin)
% GEOXY2LL - Inverse of geoLL2XY: local Cartesian (km) -> geographic (degrees).
% Longitude is returned wrapped to [-180, 180).
% Note: Uses a spherical Earth approximation (IUGG mean radius) rather than
% the WGS84 ellipsoid, introducing ~0.3% distance differences.

    lat0 = origin(1);  lon0 = origin(2);
    R  = geoEarthRadiusKm();
    xr = x ./ R;  yr = y ./ R;

    rho = hypot(xr, yr);                   % = angular distance c
    assert(all(rho(:) < pi), ...
        'geoXY2LL:AngularDistanceExceeded', ...
        'Angular distance rho (%.4f rad) exceeds pi (antipode); check local coordinates or origin.', max(rho(:)));
    sc  = sin(rho);  cc = cos(rho);
    s0  = sind(lat0); c0 = cosd(lat0);

    sc_over_rho = ones(size(rho));
    nz = rho > 1e-12;
    sc_over_rho(nz) = sc(nz) ./ rho(nz);

    sinphi = cc .* s0 + yr .* sc_over_rho .* c0;
    sinphi = max(min(sinphi, 1), -1);
    lat    = asind(sinphi);

    dlon = atan2d(xr .* sc, rho .* c0 .* cc - yr .* s0 .* sc);
    lon  = geoWrapLon(lon0 + dlon);
end
