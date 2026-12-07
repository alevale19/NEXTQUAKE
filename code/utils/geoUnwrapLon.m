function lonOut = geoUnwrapLon(lon, refLon)
% GEOUNWRAPLON - Longitudes made continuous around a reference longitude.
%   Use ONLY for plotting, so that faults crossing the antimeridian are drawn
%   as one continuous line (e.g. 179.5 -> 180.5 instead of 179.5 -> -179.5).
%   Result lies in [refLon-180, refLon+180).
%
%   Typical use in any plot function:
%       lonP = geoUnwrapLon(lon, faultResults(1).modelOrigin(2));
    lonOut = refLon + geoWrapLon(lon - refLon);
end
