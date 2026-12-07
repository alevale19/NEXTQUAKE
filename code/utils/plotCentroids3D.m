function plotCentroids3D(faultResults, subsectionData)
% PLOTCENTROIDS3D - 3D view in Longitude / Latitude / Depth: surface traces and subsection centroids.
%
% The previous version converted the traces with deg2utm while X_km/Y_km are in the model frame,
% so traces and centroids were in different systems. Now everything is geographic:
%   x = longitude (unwrapped around the model origin), y = latitude, z = -depth (km),
% with true scale (1 deg of latitude = 111.19 km) and latitude-corrected longitude.

    mo   = geoGetModelOrigin(faultResults, subsectionData);
    lat0 = mo(1);
    UL   = @(lon) geoUnwrapLon(lon, mo(2));

    figure('Name', '3D Fault System', 'Color', 'w');
    ax = axes;  hold(ax, 'on');

    % 1. Surface traces (Z = 0)
    for nf = 1:numel(faultResults)
        f = faultResults(nf);
        plot3(ax, UL(f.coordsWGS(:,1)), f.coordsWGS(:,2), zeros(size(f.coordsWGS(:,1))), ...
              'b-', 'LineWidth', 1.5);
    end

    % 2. Subsection centroids (mean of the 4 corners, longitudes unwrapped first)
    lonC = mean(UL([subsectionData.Lon1, subsectionData.Lon2, subsectionData.Lon3, subsectionData.Lon4]), 2);
    latC = mean([subsectionData.Lat1, subsectionData.Lat2, subsectionData.Lat3, subsectionData.Lat4], 2);
    scatter3(ax, lonC, latC, -subsectionData.Z_km, 25, subsectionData.Z_km, 'filled', 'MarkerEdgeColor', 'k');

    % 3. Formatting
    colormap(ax, flipud(hot(256)));
    cb = colorbar(ax);  ylabel(cb, 'Depth (km)');
    xlabel(ax, 'Longitude (°)');  ylabel(ax, 'Latitude (°)');  zlabel(ax, 'Depth (km)');
    title(ax, '3D View: Fault Surface Traces & Subsection Centroids');
    geoSetMapAxes(ax, lat0);                                    % grid, box, wrapped longitude ticks
    daspect(ax, [1 / cosd(min(abs(lat0), 80)), 1, geoEarthRadiusKm() * pi / 180]);   % true scale: z in km
    view(ax, 3);
    hold(ax, 'off');
end
