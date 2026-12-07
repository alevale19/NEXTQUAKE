function plotFaultSystem(faultResults, params)
% PLOTFAULTSYSTEM - Two 2D maps in Longitude/Latitude:
%   1. fault geometry (surface trace, mesh box from the upper seismogenic edge, constraint sites)
%   2. fault systems (clusters)
% Faults crossing the antimeridian are drawn continuously (geoUnwrapLon) and the aspect ratio is
% corrected for latitude (geoSetMapAxes).

    if isempty(faultResults)
        warning('No fault data available to plot.');
        return;
    end
    if nargin < 2 || isempty(params), params = struct(); end

    mo   = geoGetModelOrigin(faultResults);
    lat0 = mo(1);
    UL   = @(lon) geoUnwrapLon(lon, mo(2));

    % =========================================================
    % FIGURE 1: MAP GEOMETRY & MESH BOX
    % =========================================================
    figure('Name', 'Fault Discretization Map', 'Color', 'w');
    ax = axes;  hold(ax, 'on');

    h1 = []; h2 = []; h3 = []; h4 = [];
    for nf = 1:numel(faultResults)
        f = faultResults(nf);
        x = UL(f.coordsWGS(:,1));  y = f.coordsWGS(:,2);

        % surface trace
        h1 = plot(ax, x, y, 'b-', 'LineWidth', 2);

        if isfield(f, 'lat_mesh') && isfield(f, 'lon_mesh')
            LX = UL(f.lon_mesh);  LY = f.lat_mesh;
            h4 = plot(ax, LX,  LY,  'k-', 'LineWidth', 0.5);          % lines along strike
            plot(ax, LX', LY', 'k-', 'LineWidth', 0.5);               % lines along dip
            h2 = plot(ax, LX(:, end), LY(:, end), 'r--', 'LineWidth', 1);               % bottom trace
            h3 = plot(ax, LX(:, 1),   LY(:, 1),   'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 4);  % upper edge nodes
        end

        text(ax, x(1), y(1), f.Name, 'FontSize', 8, 'FontWeight', 'bold', 'Interpreter', 'none');
    end

    % --- constraint sites (any longitude convention is accepted) ---
    h_paleo = []; h_point = [];
    if isfield(params, 'filePaleo') && ~isempty(params.filePaleo) && exist(params.filePaleo, 'file')
        pal = readtable(params.filePaleo);
        if all(ismember({'Lon', 'Lat'}, pal.Properties.VariableNames))
            h_paleo = plot(ax, UL(pal.Lon), pal.Lat, 'gd', 'MarkerSize', 8, ...
                           'MarkerFaceColor', 'g', 'LineWidth', 1.2);
        end
    end
    if isfield(params, 'filePointSR') && ~isempty(params.filePointSR) && exist(params.filePointSR, 'file')
        pSR = readtable(params.filePointSR);
        if all(ismember({'Lon', 'Lat'}, pSR.Properties.VariableNames))
            h_point = plot(ax, UL(pSR.Lon), pSR.Lat, 'ms', 'MarkerSize', 7, ...
                           'MarkerFaceColor', 'm', 'LineWidth', 1.2);
        end
    end

    xlabel(ax, 'Longitude (°)');  ylabel(ax, 'Latitude (°)');
    title(ax, 'Fault System Geometry');
    geoSetMapAxes(ax, lat0);

    hs = []; labs = {};
    if ~isempty(h1),      hs(end+1) = h1;      labs{end+1} = 'Surface Trace (Z=0)'; end
    if ~isempty(h2),      hs(end+1) = h2;      labs{end+1} = 'Bottom Trace (lowerST)'; end
    if ~isempty(h3),      hs(end+1) = h3;      labs{end+1} = 'Upper Edge Nodes (upperST)'; end
    if ~isempty(h4),      hs(end+1) = h4(1);   labs{end+1} = 'Mesh Box (Subsections)'; end
    if ~isempty(h_paleo), hs(end+1) = h_paleo; labs{end+1} = 'Paleo Sites'; end
    if ~isempty(h_point), hs(end+1) = h_point; labs{end+1} = 'Point Slip Rates'; end
    if ~isempty(hs), legend(ax, hs, labs, 'Location', 'northeastoutside'); end

    % =========================================================
    % FIGURE 2: FAULT SYSTEMS (CLUSTERS)
    % =========================================================
    figure('Name', 'Fault Clusters', 'Color', 'w');
    ax = axes;  hold(ax, 'on');

    if isfield(faultResults, 'SystemID')
        allIDs = [faultResults.SystemID];
        uIDs = unique(allIDs);
        nSystems = numel(uIDs);
        cmap = lines(nSystems);
        for nf = 1:numel(faultResults)
            f = faultResults(nf);
            c = cmap(uIDs == f.SystemID, :);
            plot(ax, UL(f.coordsWGS(:,1)), f.coordsWGS(:,2), '-', 'Color', c, 'LineWidth', 3);
        end
        title(ax, sprintf('Fault Clusters: %d Independent Systems Identified', nSystems));
    else
        title(ax, 'Fault Clusters (SystemID not available: run groupFaultSystems)');
    end
    xlabel(ax, 'Longitude (°)');  ylabel(ax, 'Latitude (°)');
    geoSetMapAxes(ax, lat0);
end
