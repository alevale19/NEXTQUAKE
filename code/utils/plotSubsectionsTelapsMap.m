function plotSubsectionsTelapsMap(faultResults, subsectionData)
% PLOTSUBSECTIONSTELAPSMAP - Map of subsections coloured by Telaps (years since the last event),
% in Longitude / Latitude. Subsections without a known elapsed time are drawn in grey.
% All polygons are drawn at once from subsectionData (the previous version searched the table once
% per subsection and wrapped everything in try/catch).

    mo   = geoGetModelOrigin(faultResults, subsectionData);
    lat0 = mo(1);
    UL   = @(lon) geoUnwrapLon(lon, mo(2));

    PX = UL([subsectionData.Lon1, subsectionData.Lon2, subsectionData.Lon3, subsectionData.Lon4]');
    PY = [subsectionData.Lat1, subsectionData.Lat2, subsectionData.Lat3, subsectionData.Lat4]';

    Telaps = subsectionData.Telaps;
    valid  = Telaps(~isnan(Telaps));
    if isempty(valid)
        lims = [0 100];
    else
        lims = [min(valid), max(valid)];
        if lims(1) == lims(2), lims(2) = lims(1) + 100; end
    end

    figure('Name', 'Subsections Time Elapsed Map', 'Color', 'w');
    ax = axes;
    geoDrawSubsections(ax, PX, PY, Telaps, jet(256), lims);
    cb = colorbar(ax);  cb.Label.String = 'Years since last event';
    title(ax, 'Subsections years since last event map');
    xlabel(ax, 'Longitude (°)');  ylabel(ax, 'Latitude (°)');
    geoSetMapAxes(ax, lat0);
end
