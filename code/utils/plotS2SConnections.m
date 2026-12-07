function plotS2SConnections(faultResults, Global_Subsections_Data, A_S2S)
% PLOTS2SCONNECTIONS - S2S propagation bridges in native Longitude / Latitude, using the mean of the
% 4 corners of each subsection. Connections across the antimeridian are drawn as short segments
% (longitudes unwrapped around the model origin), and all segments are drawn with ONE plot call.

    fprintf('Plotting S2S connections in Lon/Lat using subsection corners...\n');
    if isempty(Global_Subsections_Data) || isempty(A_S2S)
        warning('Missing data or S2S matrix. Cannot plot.');
        return;
    end

    mo   = geoGetModelOrigin(faultResults, Global_Subsections_Data);
    lat0 = mo(1);
    UL   = @(lon) geoUnwrapLon(lon, mo(2));
    G    = Global_Subsections_Data;

    figure('Name', 'S2S Propagation Bridges', 'Color', 'w');
    ax = axes;  hold(ax, 'on');

    subLon = mean(UL([G.Lon1, G.Lon2, G.Lon3, G.Lon4]), 2);
    subLat = mean([G.Lat1, G.Lat2, G.Lat3, G.Lat4], 2);

    faultIDs   = G.Fault_ID;
    uniqueFIDs = unique(faultIDs);
    nFaults    = numel(uniqueFIDs);
    cmap       = colorcube(max(nFaults, 2));

    % --- connections (each pair once) as a single NaN-separated polyline ---
    [rows, cols] = find(triu(A_S2S, 1));
    if ~isempty(rows)
        X = [subLon(rows)'; subLon(cols)'; nan(1, numel(rows))];
        Y = [subLat(rows)'; subLat(cols)'; nan(1, numel(rows))];
        plot(ax, X(:), Y(:), 'k-', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    end

    % --- nodes and fault labels on top ---
    hasFaultNames = ~isempty(faultResults) && isstruct(faultResults) && isfield(faultResults, 'Name');

    for k = 1:nFaults
        fid = uniqueFIDs(k);
        idx = find(faultIDs == fid);
        if isempty(idx), continue; end

        plot(ax, subLon(idx), subLat(idx), 'o', 'MarkerFaceColor', cmap(k, :), ...
             'MarkerEdgeColor', 'k', 'MarkerSize', 5, 'HandleVisibility', 'off');

        if hasFaultNames && isscalar(fid) && fid >= 1 && fid <= numel(faultResults) && ...
                fid == floor(fid) && ~isempty(faultResults(fid).Name)
            fName = faultResults(fid).Name;
        else
            fName = sprintf('Fault %d', fid);
        end

        text(ax, mean(subLon(idx)), mean(subLat(idx)), [' ' fName], ...
             'FontSize', 7.5, 'FontWeight', 'bold', 'Interpreter', 'none', ...
             'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    end

    xlabel(ax, 'Longitude (°)');  ylabel(ax, 'Latitude (°)');
    title(ax, 'S2S propagation bridges');
    geoSetMapAxes(ax, lat0);
    hold(ax, 'off');
end
