function exportInputToOpenQuake(bestRates, outputs, invData, All_Rupture_Candidates, faultResults, params, varargin)
% EXPORTINPUTTOOPENQUAKE - Generates OpenQuake source files (Poisson always, BPT if available)
% from the exact geographic mesh vertices of faultResults and the output rates.
%
% Optional 7th argument:
%   subsectionData : table with Global_ID, Lon, Lat, Depth used to verify
%                    positional alignment of the global subsection ordering.
%
% Geometry: longitude/latitude (WGS84 degrees, canonical [-180,180)) and depth (km, positive down),
% the format OpenQuake expects. No UTM or local coordinates are used.

    fprintf('Exporting active ruptures to OpenQuake SourceModel format...\n');

    % --- Step A: directory, window and rates --------------------------------
    outputDir = './Output/OpenQuake_Ruptures';
    if ~exist(outputDir, 'dir'), mkdir(outputDir); end
    rateThreshold = params.rateThr;

    tWin = NaN;
    if isstruct(params) && isfield(params, 'forTwind') && ~isempty(params.forTwind) && isscalar(params.forTwind)
        tWin = double(params.forTwind);
    end

    poissonRates = bestRates.mean(:);
    hasBPT = isstruct(outputs) && isfield(outputs, 'bestRates_BPT') && ~isempty(outputs.bestRates_BPT);
    if hasBPT
        bptRates = outputs.bestRates_BPT(:);
        assert(numel(bptRates) == numel(poissonRates), ...
            'exportInputToOpenQuake:SizeMismatch', ...
            'outputs.bestRates_BPT length (%d) does not match bestRates.mean (%d).', ...
            numel(bptRates), numel(poissonRates));

        if ~isfinite(tWin) || tWin <= 0
            warning('exportInputToOpenQuake:MissingForecastWindow', ...
                'params.forTwind is missing or invalid; BPT rates are window-dependent and OpenQuake treats occurRates as stationary Poisson.');
            bptModelName = 'BPT rates model (WARNING: params.forTwind missing/invalid; valid only for forecast window)';
            bptFileName  = 'OQ_Source_Model_BPT.xml';
        else
            fprintf('  -> BPT rates found (window = %g yr): generating Poisson and window-specific BPT models.\n', tWin);
            bptModelName = sprintf('BPT rates model, VALID ONLY for investigation_time = %g yr (params.forTwind)', tWin);
            bptFileName  = sprintf('OQ_Source_Model_BPT_%gyr.xml', tWin);
        end
        activeRupIdx = find(poissonRates > rateThreshold | bptRates > rateThreshold);
    else
        fprintf('  -> BPT rates NOT found: Poisson only.\n');
        activeRupIdx = find(poissonRates > rateThreshold);
    end

    numActive = numel(activeRupIdx);
    fprintf('  -> %d significant active ruptures (rate > %.1e).\n', numActive, rateThreshold);

    % --- Step B: per-subsection geometry, computed once ----------------------
    % Global ordering identical to computeSubsectionCentroids (fault, strike s, dip d)
    nSub = sum([faultResults.m] .* [faultResults.n]);
    quadStr   = cell(nSub, 1);
    area_g    = zeros(nSub, 1);
    rake_g    = zeros(nSub, 1);
    centLon_g = zeros(nSub, 1);
    centLat_g = zeros(nSub, 1);
    centZ_g   = zeros(nSub, 1);

    g = 0;
    for nf = 1:numel(faultResults)
        f = faultResults(nf);
        cellW = f.Width / f.n;
        for s = 1:f.m
            for d = 1:f.n
                g = g + 1;
                Lon_v = [f.lon_mesh(s, d), f.lon_mesh(s+1, d), f.lon_mesh(s+1, d+1), f.lon_mesh(s, d+1)];
                Lat_v = [f.lat_mesh(s, d), f.lat_mesh(s+1, d), f.lat_mesh(s+1, d+1), f.lat_mesh(s, d+1)];
                Z_v   = [f.depth_mesh(s, d), f.depth_mesh(s+1, d), f.depth_mesh(s+1, d+1), f.depth_mesh(s, d+1)];

                % OpenQuake posList: "lon lat depth" for each of the 4 corners
                parts = cell(1, 4);
                for v = 1:4
                    parts{v} = sprintf('%.5f %.5f %.2f', Lon_v(v), Lat_v(v), Z_v(v));
                end
                quadStr{g} = strjoin(parts, ' ');

                % along-strike length of the subsection (3D chord between its two top nodes), km
                [x1, y1, z1] = geoECEF(Lat_v(1), Lon_v(1), Z_v(1));
                [x2, y2, z2] = geoECEF(Lat_v(2), Lon_v(2), Z_v(2));
                area_g(g) = norm([x1 - x2, y1 - y2, z1 - z2]) * cellW;
                rake_g(g) = f.Rake;

                centLon_g(g) = mean(Lon_v);
                centLat_g(g) = mean(Lat_v);
                centZ_g(g)   = mean(Z_v);
            end
        end
    end
    assert(g == nSub, 'exportInputToOpenQuake:CountMismatch', 'Subsection count mismatch.');

    % Optional positional alignment check against subsectionData (7th argument)
    subsectionData = [];
    if ~isempty(varargin) && ~isempty(varargin{1})
        subsectionData = varargin{1};
    end

    sampleIdx = unique(round(linspace(1, nSub, min(nSub, 20))));
    [cx_mesh, cy_mesh, cz_mesh] = geoECEF(centLat_g(sampleIdx), centLon_g(sampleIdx), centZ_g(sampleIdx));
    p_mesh = [cx_mesh(:), cy_mesh(:), cz_mesh(:)];

    checkedAlignment = false;
    if istable(subsectionData) && ismember('Global_ID', subsectionData.Properties.VariableNames)
        vars = subsectionData.Properties.VariableNames;
        [found, loc] = ismember(sampleIdx, subsectionData.Global_ID);
        if any(found)
            rIdx = loc(found);
            if all(ismember({'LonC', 'LatC', 'Z_km'}, vars))
                [cx_ref, cy_ref, cz_ref] = geoECEF(subsectionData.LatC(rIdx), subsectionData.LonC(rIdx), subsectionData.Z_km(rIdx));
                p_ref = [cx_ref(:), cy_ref(:), cz_ref(:)];
                maxErr_km = max(vecnorm(p_mesh(found, :) - p_ref, 2, 2));
                checkedAlignment = true;
            elseif all(ismember({'Xe_km', 'Ye_km', 'Ze_km'}, vars))
                p_ref = [subsectionData.Xe_km(rIdx), subsectionData.Ye_km(rIdx), subsectionData.Ze_km(rIdx)];
                maxErr_km = max(vecnorm(p_mesh(found, :) - p_ref, 2, 2));
                checkedAlignment = true;
            end
        end
    elseif isstruct(invData) && all(isfield(invData, {'subLon', 'subLat', 'subDepth'})) && ...
            numel(invData.subLon) >= max(sampleIdx)
        [cx_ref, cy_ref, cz_ref] = geoECEF(invData.subLat(sampleIdx), invData.subLon(sampleIdx), invData.subDepth(sampleIdx));
        p_ref = [cx_ref(:), cy_ref(:), cz_ref(:)];
        maxErr_km = max(vecnorm(p_mesh - p_ref, 2, 2));
        checkedAlignment = true;
    end

    if checkedAlignment
        tol_km = 2.0;
        assert(maxErr_km <= tol_km, ...
            'exportInputToOpenQuake:GeometryMisalignment', ...
            'Subsection centroid mismatch up to %.2f km (> %.2f km): check faultResults ordering/filtering vs Global_IDs.', ...
            maxErr_km, tol_km);
        fprintf('  -> Geometry alignment verified on %d sample subsections (max diff = %.2f km).\n', numel(sampleIdx), maxErr_km);
    else
        warning('exportInputToOpenQuake:UnverifiedAlignment', ...
            'No reference subsection centroids provided (pass subsectionData as optional 7th arg) to verify Global_ID ordering.');
    end

    rakeRad = rake_g * pi / 180;

    % --- Step C: XML documents ------------------------------------------------
    [docNode_P, srcGroupNode_P] = createBaseOQDocument('Poisson Stationary Model');
    if hasBPT
        [docNode_BPT, srcGroupNode_BPT] = createBaseOQDocument(bptModelName);
        if isfinite(tWin) && tWin > 0
            noteStr = sprintf([' OpenQuake treats <occurRates> as stationary Poisson rates (P = 1 - exp(-rate * T)). ' ...
                               'These BPT rates correspond to forecast window params.forTwind = %g yr: ' ...
                               'set investigation_time = %g yr in OpenQuake and do not reuse for other windows.'], tWin, tWin);
        else
            noteStr = [' OpenQuake treats <occurRates> as stationary Poisson rates (P = 1 - exp(-rate * T)). ' ...
                       'BPT rates are forecast-window dependent; verify forecast window before running OpenQuake.'];
        end
        docNode_BPT.getDocumentElement.appendChild(docNode_BPT.createComment(noteStr));
    end

    % --- Step D: loop over active ruptures ------------------------------------
    for i = 1:numActive
        rupID = activeRupIdx(i);
        mw    = invData.Mw(rupID);

        if iscell(All_Rupture_Candidates)
            subs = All_Rupture_Candidates{rupID};
        elseif istable(All_Rupture_Candidates)
            subs = All_Rupture_Candidates.Global_IDs{rupID};
        else
            subs = All_Rupture_Candidates(rupID, :);
        end
        if iscell(subs), subs = [subs{:}]; end
        subs = double(subs(:));

        posListStr = strjoin(quadStr(subs)', ' ');

        % area-weighted CIRCULAR mean rake, in [-180, 180]
        w = area_g(subs);
        meanRake = atan2d(sum(w .* sin(rakeRad(subs))), sum(w .* cos(rakeRad(subs))));

        if poissonRates(rupID) > rateThreshold
            appendRuptureNode(docNode_P, srcGroupNode_P, rupID, poissonRates(rupID), mw, meanRake, posListStr);
        end
        if hasBPT && bptRates(rupID) > rateThreshold
            appendRuptureNode(docNode_BPT, srcGroupNode_BPT, rupID, bptRates(rupID), mw, meanRake, posListStr);
        end
    end

    % --- Step E: save ---------------------------------------------------------
    filePoisson = fullfile(outputDir, 'OQ_Source_Model_Poisson.xml');
    xmlwrite(filePoisson, docNode_P);
    fprintf('Poisson OpenQuake XML model saved at: %s\n', filePoisson);
    if hasBPT
        fileBPT = fullfile(outputDir, bptFileName);
        xmlwrite(fileBPT, docNode_BPT);
        fprintf('BPT OpenQuake XML model saved at:     %s\n', fileBPT);
    end
end

% =========================================================================
% HELPER FUNCTIONS
% =========================================================================
function [docNode, srcGroupNode] = createBaseOQDocument(modelName)
    docNode = com.mathworks.xml.XMLUtils.createDocument('nrml');
    nrmlNode = docNode.getDocumentElement;
    nrmlNode.setAttribute('xmlns', 'http://openquake.org/xmlns/nrml/0.5');
    nrmlNode.setAttribute('xmlns:gml', 'http://www.opengis.net/gml');

    srcModelNode = docNode.createElement('sourceModel');
    srcModelNode.setAttribute('name', modelName);
    nrmlNode.appendChild(srcModelNode);

    srcGroupNode = docNode.createElement('sourceGroup');
    srcGroupNode.setAttribute('name', 'rupture group');
    srcGroupNode.setAttribute('tectonicRegion', 'Active Shallow Crust');
    srcModelNode.appendChild(srcGroupNode);
end

function appendRuptureNode(docNode, srcGroupNode, rupID, rate, mw, meanRake, posListStr)
    faultSrcNode = docNode.createElement('characteristicFaultSource');
    faultSrcNode.setAttribute('id', sprintf('%d', rupID));
    faultSrcNode.setAttribute('name', sprintf('rupture %d', rupID));
    srcGroupNode.appendChild(faultSrcNode);

    mfdNode = docNode.createElement('arbitraryMFD');
    faultSrcNode.appendChild(mfdNode);

    occurRatesNode = docNode.createElement('occurRates');
    occurRatesNode.appendChild(docNode.createTextNode(sprintf('%.6e', rate)));
    mfdNode.appendChild(occurRatesNode);

    magnitudesNode = docNode.createElement('magnitudes');
    magnitudesNode.appendChild(docNode.createTextNode(sprintf('%.3f', mw)));
    mfdNode.appendChild(magnitudesNode);

    rakeNode = docNode.createElement('rake');
    rakeNode.appendChild(docNode.createTextNode(sprintf('%.1f', meanRake)));
    faultSrcNode.appendChild(rakeNode);

    surfaceWrapperNode = docNode.createElement('surface');
    faultSrcNode.appendChild(surfaceWrapperNode);

    gridSurfNode = docNode.createElement('griddedSurface');
    surfaceWrapperNode.appendChild(gridSurfNode);

    posListNode = docNode.createElement('gml:posList');
    posListNode.appendChild(docNode.createTextNode(posListStr));
    gridSurfNode.appendChild(posListNode);
end
