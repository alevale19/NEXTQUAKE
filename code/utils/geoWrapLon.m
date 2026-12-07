function lon = geoWrapLon(lon)
% GEOWRAPLON - Wraps longitudes (degrees) to [-180, 180).
%   Accepts both 0..360 and -180..180 conventions.
    lon = mod(lon + 180, 360) - 180;
end
