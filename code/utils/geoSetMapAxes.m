function geoSetMapAxes(ax, latCenter)
% GEOSETMAPAXES - Formats an axes that plots Longitude (x) / Latitude (y) in degrees.
%   * correct aspect ratio: 1 deg of longitude is drawn cos(lat) times shorter than
%     1 deg of latitude (plain "axis equal" stretches maps at high latitude)
%   * longitude tick labels wrapped back to [-180, 180] when the data were
%     unwrapped around the antimeridian (geoUnwrapLon), e.g. 181 -> -179
%
%   Call it AFTER plotting:   geoSetMapAxes(gca, lat0)
    latCenter = min(max(abs(latCenter), 0), 80);     % avoid extreme stretching near the poles
    daspect(ax, [1 / cosd(latCenter), 1, 1]);
    grid(ax, 'on');  box(ax, 'on');

    xt = xticks(ax);
    if any(xt > 180 | xt < -180)
        xticks(ax, xt);
        xticklabels(ax, compose('%g', geoWrapLon(xt)));
    end
end
