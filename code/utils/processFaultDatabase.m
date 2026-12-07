function results = processFaultDatabase(Faultdata, params, subSectLength)
% PROCESSFAULTDATABASE - Processes the fault database to build a 3D discretization mesh.
%
% GLOBAL GEOGRAPHIC FRAMEWORK (no UTM zones, no toolbox):
%   * Input and output coordinates are geographic [lon lat] (WGS84, degrees).
%   * Each fault is built in its OWN local azimuthal-equidistant frame
%     (origin = centre of its trace), so lengths, widths, azimuths and the
%     dip offset are accurate anywhere on Earth, at any latitude and across
%     the antimeridian.
%   * One MODEL-WIDE origin (results(nf).modelOrigin) is stored for the
%     common X/Y km frame used later (computeSubsectionCentroids, constraints).
% Fault and subsection IDs are assigned internally by NEXTQUAKE in file order.
% Any ID column in the input database is ignored.

    n_Mainfault = size(Faultdata, 1);
    fprintf('You have %i Mainfaults in the DB\n', n_Mainfault);
    R_km   = geoEarthRadiusKm();
    tol_km = 1e-3;                          % vertices closer than 1 m are duplicates

    % =================================================================
    % PASS 1: LOAD, CLEAN, MODEL ORIGIN, LENGTHS, DIAGNOSTIC WARNING
    % =================================================================
    traces     = cell(n_Mainfault, 1);      % cleaned [lon lat] per fault
    origins    = zeros(n_Mainfault, 2);     % local frame origin per fault [lat0 lon0]
    dips       = zeros(n_Mainfault, 1);
    lengths_km = zeros(n_Mainfault, 1);
    areas_km2  = zeros(n_Mainfault, 1);

    for nf = 1:n_Mainfault
        faultName = char(Faultdata.FaultName(nf));
        [~, coordsWGS, ~] = prepareCoordinates(faultName, params.coordSystem);
        if isempty(coordsWGS) || size(coordsWGS, 2) < 2
            error('Fault "%s": no coordinates found.', faultName);
        end
        coordsWGS = coordsWGS(:, 1:2);                      % [lon lat]

        bad = any(~isfinite(coordsWGS), 2);
        if any(bad)
            warning('Fault "%s": %d non-finite vertices removed.', faultName, nnz(bad));
            coordsWGS(bad, :) = [];
        end
        if any(abs(coordsWGS(:,2)) > 90)
            error('Fault "%s": latitude outside [-90, 90]. Are columns swapped (lat/lon)?', faultName);
        end
        coordsWGS(:,1) = geoWrapLon(coordsWGS(:,1));        % accepts 0..360 and -180..180

        % Remove consecutive duplicate vertices (they break the interpolation)
        org = geoOrigin(coordsWGS(:,2), coordsWGS(:,1));
        [xk, yk] = geoLL2XY(coordsWGS(:,2), coordsWGS(:,1), org);
        keep = [true; hypot(diff(xk), diff(yk)) > tol_km];
        if any(~keep)
            fprintf('   Fault "%s": %d duplicate vertices removed.\n', faultName, nnz(~keep));
        end
        coordsWGS = coordsWGS(keep, :);
        if size(coordsWGS, 1) < 2
            error('Fault "%s": fewer than 2 distinct vertices.', faultName);
        end

        % Geometry validation
        dip_deg = Faultdata.Dip(nf);
        if ~isfinite(dip_deg) || dip_deg < 0 || dip_deg > 90
            error('Fault "%s": Dip = %g is invalid (must be in [0, 90]; use Strike/Rake for direction).', ...
                  faultName, dip_deg);
        end
        if dip_deg < 0.01
            warning('Fault "%s" has dip very small (%.4g deg); forcing to 1 deg to avoid division by zero. Double check this number.', ...
                    faultName, dip_deg);
            dip_deg = 1.0;
        end
        seisThick = Faultdata.lowerST(nf) - Faultdata.upperST(nf);
        if ~(seisThick > 0)
            error('Fault "%s": lowerST must be greater than upperST.', faultName);
        end

        [xk, yk] = geoLL2XY(coordsWGS(:,2), coordsWGS(:,1), org);
        traces{nf}     = coordsWGS;
        origins(nf,:)  = org;
        dips(nf)       = dip_deg;
        lengths_km(nf) = sum(hypot(diff(xk), diff(yk)));
        areas_km2(nf)  = lengths_km(nf) * seisThick / sind(dip_deg);
    end

    % --- model-wide origin (common X/Y frame) and extent check ---
    allLonLat = vertcat(traces{:});                         % [lon lat] of every vertex
    allLon = allLonLat(:,1);
    allLat = allLonLat(:,2);
    modelOrigin = geoOrigin(allLat, allLon);
    [xm, ym] = geoLL2XY(allLat, allLon, modelOrigin);
    c = max(hypot(xm, ym)) / R_km;                          % max angular distance (rad)
    distortion = (c / sin(c) - 1) * 100;                    % % stretch at the model edge
    fprintf('Model origin: lat %.3f, lon %.3f | max distance from origin: %.0f km\n', ...
            modelOrigin(1), modelOrigin(2), c * R_km);
    if distortion > 1
        warning(['The model spans %.0f km from its centre: distances in the common X/Y frame are distorted by up to %.1f%% ' ...
                 'at the edge. Use the ECEF centroid columns (Xe_km,Ye_km,Ze_km) for inter-fault distances.'], ...
                 c * R_km, distortion);
    end

    % --- critical (shortest) fault ---
    valid = find(lengths_km > 0);
    [minFaultLength, k] = min(lengths_km(valid));
    minIdx = valid(k);
    criticalFaultName = char(Faultdata.FaultName(minIdx));
    if minFaultLength < subSectLength
        suggestedMw = seismicScalingEngine(areas_km2(minIdx), 'Area2Mw', params.faultMechanism);
        if params.forecastMw > suggestedMw
            warning(['The shortest fault trace in the database (%s: %.2f km) is shorter than the chosen subsection length (%.2f km).\n' ...
                     'As a result, your target forecast Mw (%.2f) cannot be properly discretized on this fault.\n'], ...
                     criticalFaultName, minFaultLength, subSectLength, params.forecastMw);
        end
    end

    % =================================================================
    % PASS 2: MAIN PROCESSING LOOP
    % =================================================================
    results = struct();

    for nf = 1:n_Mainfault
        faultName = char(Faultdata.FaultName(nf));
        coordsWGS = traces{nf};                 % [lon lat]
        org       = origins(nf, :);             % local frame origin [lat0 lon0]

        % local frame (metres): X = East, Y = North
        [xk, yk]  = geoLL2XY(coordsWGS(:,2), coordsWGS(:,1), org);
        coordsLoc = [xk, yk] * 1000;

        % local metres -> [lat, lon]
        local2deg = @(x_m, y_m) geoXY2LL(x_m / 1000, y_m / 1000, org);

        % 3) RIGHT-HAND RULE
        [coordsLoc, coordsWGS, flipped] = enforceRightHandRule(coordsLoc, coordsWGS, Faultdata.Strike(nf), faultName);

        % 4) GEOMETRY PARAMETERS
        dip_deg    = dips(nf);
        seisThick  = Faultdata.lowerST(nf) - Faultdata.upperST(nf);
        rake       = Faultdata.Rake(nf);
        faultWidth = seisThick / sind(dip_deg);

        % 4.a) CREEP TREATMENT (UCERF3-like)
        creep_fraction = Faultdata.CreepFraction(nf);
        if ~isfinite(creep_fraction) || creep_fraction < 0 || creep_fraction > 1
            error('Fault "%s": CreepFraction = %g must be in [0, 1].', faultName, creep_fraction);
        end
        if creep_fraction <= 0.4
            aseismicity_factor   = creep_fraction;
            coupling_coefficient = 1.0;
        else
            aseismicity_factor   = 0.4;
            coupling_coefficient = 1.0 - ((creep_fraction - 0.4) / (1.0 - 0.4));
        end

        % 5) FAULT LENGTH & DISCRETIZATION SEGMENTS
        % with a tollerance of 5%. 500 mt if the length is 19.5 km and subLength
        % = 10 km, ratio is 1.95 and give 1 subsection. adding 0.05, the ratio is 2
        % and give 2 subsections. to avoid a discretizaion much larger than
        % the one expected by forecast Mw.

        totalLength_km = lengths_km(nf);
        ratioL = totalLength_km/subSectLength;
        ratioW = faultWidth/subSectLength;
        m_segments = max(floor(ratioL+0.05), 1);
        n_segments = max(floor(ratioW+0.05), 1);

        % 6) DIP DIRECTION & PROJECTIONS (local frame, metres)
        meanDipDir    = computeMeanDipDirection(coordsLoc);
        direction_rad = meanDipDir * pi / 180;

        dist_upper_m = (Faultdata.upperST(nf) * 1000) / tand(dip_deg);
        delta_E_up   = dist_upper_m * sin(direction_rad);
        delta_N_up   = dist_upper_m * cos(direction_rad);

        dist_lower_m = (Faultdata.lowerST(nf) * 1000) / tand(dip_deg);
        delta_E_low  = dist_lower_m * sin(direction_rad);
        delta_N_low  = dist_lower_m * cos(direction_rad);

        [lat_new, lon_new] = local2deg(coordsLoc(:,1) + delta_E_low, coordsLoc(:,2) + delta_N_low);

        lat = coordsWGS(:,2);  lon = coordsWGS(:,1);
        box = [lat, lon; flipud(lat_new), flipud(lon_new); lat(1), lon(1)];

        % 7) SUBSECTION NODES ALONG STRIKE (shape-preserving pchip, no overshoot)
        distances        = [0; cumsum(hypot(diff(coordsLoc(:,1)), diff(coordsLoc(:,2))))];
        target_distances = linspace(0, distances(end), m_segments + 1);

        E_nodes_top = pchip(distances, coordsLoc(:,1), target_distances)';
        N_nodes_top = pchip(distances, coordsLoc(:,2), target_distances)';

        [lat_interp, lon_interp] = local2deg(E_nodes_top, N_nodes_top);
        [lat_translated, lon_translated] = local2deg(E_nodes_top + delta_E_low, N_nodes_top + delta_N_low);

        % MEAN GEOMETRIC AZIMUTH FROM NODES (circular mean)
        seg_azimuths = mod(atan2d(diff(E_nodes_top), diff(N_nodes_top)), 360);
        calculated_mean_azimuth = mod(atan2d(mean(sind(seg_azimuths)), mean(cosd(seg_azimuths))), 360);

        % 8) MESH DISCRETIZATION ALONG WIDTH
        lat_mesh   = zeros(m_segments + 1, n_segments + 1);
        lon_mesh   = zeros(m_segments + 1, n_segments + 1);
        depth_mesh = zeros(m_segments + 1, n_segments + 1);
        E_mesh     = zeros(m_segments + 1, n_segments + 1);   % local frame, metres
        N_mesh     = zeros(m_segments + 1, n_segments + 1);

        for j = 0:n_segments
            frac = j / n_segments;
            E_current = E_nodes_top + (delta_E_up + (delta_E_low - delta_E_up) * frac);
            N_current = N_nodes_top + (delta_N_up + (delta_N_low - delta_N_up) * frac);
            depth_mesh(:, j+1) = Faultdata.upperST(nf) + seisThick * frac;
            E_mesh(:, j+1) = E_current(:);
            N_mesh(:, j+1) = N_current(:);

            [lats, lons] = local2deg(E_current(:), N_current(:));
            lat_mesh(:, j+1) = lats;
            lon_mesh(:, j+1) = lons;
        end

        % 9) SAVE EVERYTHING TO RESULTS STRUCT
        results(nf).Fault_ID = nf;                       % always internal, in file order
        results(nf).Name     = faultName;
        results(nf).Length   = totalLength_km;
        results(nf).Width    = faultWidth;
        results(nf).lowerST  = Faultdata.lowerST(nf);
        results(nf).upperST  = Faultdata.upperST(nf);
        results(nf).Dip      = dip_deg;
        results(nf).Rake     = rake;
        results(nf).Azimuth  = calculated_mean_azimuth;
        results(nf).AseismicityFactor   = aseismicity_factor;
        results(nf).CouplingCoefficient = coupling_coefficient;

        results(nf).m = m_segments;
        results(nf).n = n_segments;
        results(nf).Flipped     = flipped;               % trace order reversed by the RHR
        results(nf).origin      = org;                   % local frame origin [lat0 lon0]
        results(nf).modelOrigin = modelOrigin;           % common frame origin [lat0 lon0]
        results(nf).utmZone     = sprintf('LocalAEQD_%.3f_%.3f', org(1), org(2));  % kept for compatibility
        results(nf).coordsWGS     = coordsWGS;           % [lon lat], canonical [-180,180)
        results(nf).coordsWGS_new = [lon_new, lat_new];
        results(nf).coordsUTM     = coordsLoc;           % local metres (name kept for compatibility)
        results(nf).lat_interp = lat_interp;
        results(nf).lon_interp = lon_interp;
        results(nf).lat_translated = lat_translated;
        results(nf).lon_translated = lon_translated;
        results(nf).box = box;
        results(nf).lat_mesh = lat_mesh;
        results(nf).lon_mesh = lon_mesh;
        results(nf).depth_mesh = depth_mesh;
        results(nf).E_mesh = E_mesh;                     % local metres, used for length/azimuth/area
        results(nf).N_mesh = N_mesh;

        fprintf('Processed: %s (ID=%i, m=%i, n=%i)%s\n', faultName, nf, m_segments, n_segments, ...
                ternary(flipped, ' [trace reversed by RHR]', ''));
    end
end

function s = ternary(cond, a, b)
    if cond, s = a; else, s = b; end
end
