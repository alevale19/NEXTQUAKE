function [X, Y, Z] = geoECEF(lat, lon, depth_km)
% GEOECEF - Geographic position + depth -> Earth-centred Cartesian (km).
% Euclidean distances between ECEF points are exact 3D distances anywhere on
% Earth (no zones, no antimeridian, no projection distortion).
    r = geoEarthRadiusKm() - depth_km;
    X = r .* cosd(lat) .* cosd(lon);
    Y = r .* cosd(lat) .* sind(lon);
    Z = r .* sind(lat);
end
