function Global_Subsections_Data = computeSubsectionCentroids(faultResults, timeSettings, params)
% COMPUTESUBSECTIONCENTROIDS - 3D centroids, 4-corner vertices, metadata and
% Telaps for all subsections.
%
% COORDINATE SYSTEMS (global, no UTM zones):
%   Lon/Lat 1-4, LonC/LatC : geographic degrees, canonical [-180,180)
%   X/Y_km (centroid, corners): common MODEL frame (azimuthal equidistant around
%       faultResults(1).modelOrigin). Same frame for every fault -> distances
%       between faults are consistent. Use geoLL2XY(...,modelOrigin) for any
%       external point (paleo sites, etc.).
%   Xe/Ye/Ze_km : Earth-centred (ECEF) centroid incl. depth. Exact 3D distances
%       anywhere on Earth, recommended for inter-fault gap computations.
%   Length_km, Width_km, Area_km2, Azimuth : computed in each fault's own local
%       frame (most accurate, consistent with faultResults(nf).Length).
%   The model origin is stored in Global_Subsections_Data.Properties.UserData.modelOrigin.
%   If you would like to save a .csv file, uncomment line 180.

    if nargin < 3, params = struct(); end
    if ~isfield(params, 'currentYear'), params.currentYear = year(datetime('now')); end
    if nargin < 2 || isempty(timeSettings), timeSettings = table(); end

    modelOrigin = faultResults(1).modelOrigin;
    total_subs  = sum([faultResults.m] .* [faultResults.n]);

    Global_ID = (1:total_subs)';
    Fault_ID  = zeros(total_subs, 1);
    FaultName = cell(total_subs, 1);
    S_idx     = zeros(total_subs, 1);
    D_idx     = zeros(total_subs, 1);

    X_km = zeros(total_subs, 1); Y_km = zeros(total_subs, 1); Z_km = zeros(total_subs, 1);
    X1_km = zeros(total_subs, 1); Y1_km = zeros(total_subs, 1); Z1_km = zeros(total_subs, 1);
    X2_km = zeros(total_subs, 1); Y2_km = zeros(total_subs, 1); Z2_km = zeros(total_subs, 1);
    X3_km = zeros(total_subs, 1); Y3_km = zeros(total_subs, 1); Z3_km = zeros(total_subs, 1);
    X4_km = zeros(total_subs, 1); Y4_km = zeros(total_subs, 1); Z4_km = zeros(total_subs, 1);

    Lon1 = zeros(total_subs, 1); Lat1 = zeros(total_subs, 1);
    Lon2 = zeros(total_subs, 1); Lat2 = zeros(total_subs, 1);
    Lon3 = zeros(total_subs, 1); Lat3 = zeros(total_subs, 1);
    Lon4 = zeros(total_subs, 1); Lat4 = zeros(total_subs, 1);

    Azimuth   = zeros(total_subs, 1);
    Length_km = zeros(total_subs, 1);
    Width_km  = zeros(total_subs, 1);
    Area_km2  = zeros(total_subs, 1);
    Coupling  = zeros(total_subs, 1);
    Aseismicity = zeros(total_subs, 1);
    Telaps    = zeros(total_subs, 1);

    curr_idx = 1;

    for nf = 1:length(faultResults)
        f = faultResults(nf);

        m_strike = f.m;
        n_dip    = f.n;
        dip_val  = f.Dip;
        z_top_fault_km = f.upperST;
        Delta_W_km = f.Width / n_dip;

        lat_mesh = f.lat_mesh;
        lon_mesh = f.lon_mesh;

        % common model frame (km) for X/Y
        [Xm, Ym] = geoLL2XY(lat_mesh(:), lon_mesh(:), modelOrigin);
        Xm = reshape(Xm, size(lat_mesh));
        Ym = reshape(Ym, size(lat_mesh));

        % fault local frame (m) for length / azimuth
        E_loc = f.E_mesh;
        N_loc = f.N_mesh;

        % Filter time settings for this fault
        faultTimeRows = table();
        if ~isempty(timeSettings) && ismember('FaultName', timeSettings.Properties.VariableNames)
            faultTimeRows = timeSettings(strcmpi(timeSettings.FaultName, f.Name), :);
        end

        for s = 1:m_strike
        % StartFrac/EndFrac refer to the ORIGINAL file order (vertex order of the input file).
        % To refer to the RHR-oriented trace instead, remove the "if f.Flipped" line.
        current_frac = (s - 0.5) / m_strike;
        if f.Flipped, current_frac = 1 - current_frac; end
        user_Telaps = NaN;

            if ~isempty(faultTimeRows)
                for r = 1:height(faultTimeRows)
                    if current_frac >= faultTimeRows.StartFrac(r) && current_frac <= faultTimeRows.EndFrac(r)
                        if ismember('LastEventYr', faultTimeRows.Properties.VariableNames)
                            user_Telaps = params.currentYear - faultTimeRows.LastEventYr(r);
                        elseif ismember('Telaps', faultTimeRows.Properties.VariableNames)
                            user_Telaps = faultTimeRows.Telaps(r);
                        end
                        break;
                    end
                end
            end

            for d = 1:n_dip
                Z_centroid_km = z_top_fault_km + ((d - 0.5) * Delta_W_km) * sind(dip_val);
                Z1_k = z_top_fault_km + ((d - 1) * Delta_W_km) * sind(dip_val);
                Z2_k = Z1_k;
                Z3_k = z_top_fault_km + (d * Delta_W_km) * sind(dip_val);
                Z4_k = Z3_k;

                X1 = Xm(s, d);     Y1 = Ym(s, d);
                X2 = Xm(s+1, d);   Y2 = Ym(s+1, d);
                X3 = Xm(s+1, d+1); Y3 = Ym(s+1, d+1);
                X4 = Xm(s, d+1);   Y4 = Ym(s, d+1);

                Lon1(curr_idx) = lon_mesh(s, d);         Lat1(curr_idx) = lat_mesh(s, d);
                Lon2(curr_idx) = lon_mesh(s+1, d);       Lat2(curr_idx) = lat_mesh(s+1, d);
                Lon3(curr_idx) = lon_mesh(s+1, d+1);     Lat3(curr_idx) = lat_mesh(s+1, d+1);
                Lon4(curr_idx) = lon_mesh(s, d+1);       Lat4(curr_idx) = lat_mesh(s, d+1);

                % azimuth and length in the fault's own frame
                dE = E_loc(s+1, d) - E_loc(s, d);
                dN = N_loc(s+1, d) - N_loc(s, d);
                az = mod(atan2d(dE, dN), 360);
                cell_length_km = hypot(dE, dN) / 1000;

                Fault_ID(curr_idx)  = nf;
                FaultName{curr_idx} = f.Name;
                S_idx(curr_idx)     = s;
                D_idx(curr_idx)     = d;

                X_km(curr_idx) = (X1 + X2 + X3 + X4) / 4;
                Y_km(curr_idx) = (Y1 + Y2 + Y3 + Y4) / 4;
                Z_km(curr_idx) = Z_centroid_km;

                X1_km(curr_idx) = X1; Y1_km(curr_idx) = Y1; Z1_km(curr_idx) = Z1_k;
                X2_km(curr_idx) = X2; Y2_km(curr_idx) = Y2; Z2_km(curr_idx) = Z2_k;
                X3_km(curr_idx) = X3; Y3_km(curr_idx) = Y3; Z3_km(curr_idx) = Z3_k;
                X4_km(curr_idx) = X4; Y4_km(curr_idx) = Y4; Z4_km(curr_idx) = Z4_k;

                Azimuth(curr_idx)   = az;
                Length_km(curr_idx) = cell_length_km;
                Width_km(curr_idx)  = Delta_W_km;
                Area_km2(curr_idx)  = cell_length_km * Delta_W_km;
                Coupling(curr_idx)  = f.CouplingCoefficient;
                Aseismicity(curr_idx) = f.AseismicityFactor;
                Telaps(curr_idx)    = user_Telaps;

                curr_idx = curr_idx + 1;
            end
        end
    end

    if ~isempty(timeSettings) && ismember('FaultName', timeSettings.Properties.VariableNames)
        knownNames = string({faultResults.Name});
        tsNames = unique(string(timeSettings.FaultName));
        unmatched = tsNames(~ismember(lower(strtrim(tsNames)), lower(strtrim(knownNames))));
        if ~isempty(unmatched)
            warning('computeSubsectionCentroids:UnknownFaultName', ...
                'timeSettings contains FaultName(s) not found in faultResults: %s. Please check the time setting input file for any typo.', strjoin(unmatched, ', '));
        end
    end
    % --- centroid in geographic degrees (for lon/lat plots) ---
    [LatC, LonC] = geoXY2LL(X_km, Y_km, modelOrigin);

    % --- centroid in ECEF (exact 3D distances anywhere on Earth) ---
    [a1, b1, c1] = geoECEF(Lat1, Lon1, Z1_km);
    [a2, b2, c2] = geoECEF(Lat2, Lon2, Z2_km);
    [a3, b3, c3] = geoECEF(Lat3, Lon3, Z3_km);
    [a4, b4, c4] = geoECEF(Lat4, Lon4, Z4_km);
    Xe_km = (a1 + a2 + a3 + a4) / 4;
    Ye_km = (b1 + b2 + b3 + b4) / 4;
    Ze_km = (c1 + c2 + c3 + c4) / 4;

    Global_Subsections_Data = table(Global_ID, Fault_ID, FaultName, S_idx, D_idx, ...
        X_km, Y_km, Z_km, ...
        X1_km, Y1_km, Z1_km, X2_km, Y2_km, Z2_km, ...
        X3_km, Y3_km, Z3_km, X4_km, Y4_km, Z4_km, ...
        Lon1, Lat1, Lon2, Lat2, Lon3, Lat3, Lon4, Lat4, ...
        Azimuth, Length_km, Width_km, Area_km2, Coupling, ...
        Aseismicity, Telaps, LonC, LatC, Xe_km, Ye_km, Ze_km);

    Global_Subsections_Data.Properties.UserData = struct('modelOrigin', modelOrigin);
    
    writetable(Global_Subsections_Data, 'Global_Subsections_Data.csv');
    
    fprintf('Step 1 finished: %d subsections generated for %d faults.\n', total_subs, length(faultResults));
end
