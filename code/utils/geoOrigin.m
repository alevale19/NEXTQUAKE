function origin = geoOrigin(lat, lon)
% GEOORIGIN - Centre [lat0 lon0] (degrees) of a set of geographic points.
% Computed as the mean of the unit vectors on the sphere, so it is correct
% across the antimeridian (a plain mean(lon) of 179 and -179 would give 0).
    lat = lat(:);  lon = lon(:);
    ok  = isfinite(lat) & isfinite(lon);
    assert(any(ok), 'geoOrigin: no finite coordinates.');
    lat = lat(ok);  lon = lon(ok);

    v = [mean(cosd(lat).*cosd(lon)), mean(cosd(lat).*sind(lon)), mean(sind(lat))];
    if norm(v) < 1e-6
        warning('geoOrigin: points are spread over the whole globe; using [0 0] as origin.');
        origin = [0 0];
        return;
    end
    lat0 = atan2d(v(3), hypot(v(1), v(2)));
    lon0 = atan2d(v(2), v(1));
    origin = [lat0, geoWrapLon(lon0)];
end
