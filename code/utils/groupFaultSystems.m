function faultResults = groupFaultSystems(faultResults, params)
% GROUPFAULTSYSTEMS - Clusters faults into systems using geometric and
% kinematic criteria (gap, azimuth, rake, dip) and connected components.
%
% GLOBAL GEOMETRY: the gap is the minimum distance between the two SURFACE
% TRACES (full polylines, densified) in ECEF coordinates. The previous
% version (NEXTQUAKE v.1.1.1) used only the straight chord first-vertex -> last-vertex, which is wrong for
% curved faults (and for long faults the chord dips below the surface).
% No toolbox, no UTM zones, valid across the antimeridian.
%
% Needs from processFaultDatabase: coordsUTM (local metres), origin, Azimuth, Rake, Dip.

    nFault    = numel(faultResults);
    maxGap_km = params.maxGap;                    % km
    maxAzDiff   = params.maxAzDiff;
    maxRakeDiff = params.maxRakeDiff;
    maxDipDiff  = params.maxDipDiff;

    % The system gap must not be smaller than the S2S bridge gaps, otherwise
    % faults that would be bridged never end up in the same system.
    s2sGap = max(params.maxGapShallow, params.maxGapDeep);
    if maxGap_km < s2sGap
        warning(['params.maxGap (%.1f km) is smaller than the S2S bridge gap (%.1f km): ' ...
                 'faults within the S2S gap may be left in different systems and never connected.'], ...
                 maxGap_km, s2sGap);
    end

    allAz   = [faultResults.Azimuth];
    allRake = [faultResults.Rake];
    allDip  = [faultResults.Dip];

    % --- densified surface traces in ECEF (km) + bounding spheres for fast pruning ---
    ds_km = min(0.25, maxGap_km / 20);            % sampling error on the gap <= ds_km
    pts = cell(nFault, 1);
    cen = zeros(nFault, 3);
    rad = zeros(nFault, 1);
    for i = 1:nFault
        pts{i} = densifyTraceECEF(faultResults(i), ds_km);
        cen(i,:) = mean(pts{i}, 1);
        rad(i)   = max(sqrt(sum((pts{i} - cen(i,:)).^2, 2)));
    end

    fprintf('Clustering %d faults into systems...\n', nFault);
    canConnect = false(nFault);

    for i = 1:nFault
        for j = i+1:nFault
            % 1. Gap between traces (bounding spheres first, exact sampled distance after)
            if norm(cen(i,:) - cen(j,:)) - rad(i) - rad(j) > maxGap_km, continue; end
            if minDistPointSets(pts{i}, pts{j}) > maxGap_km, continue; end

            % 2. Azimuth difference (strike has a 180-degree ambiguity)
            dAz = mod(abs(allAz(i) - allAz(j)) + 90, 180) - 90;
            if abs(dAz) > maxAzDiff, continue; end

            % 3. Rake difference (circular)
            dRake = abs(allRake(i) - allRake(j));
            if dRake > 180, dRake = 360 - dRake; end
            if dRake > maxRakeDiff, continue; end

            % 4. Dip difference
            if abs(allDip(i) - allDip(j)) > maxDipDiff, continue; end

            canConnect(i,j) = true;
            canConnect(j,i) = true;
        end
    end

    systemIDs = conncomp(graph(canConnect));
    for i = 1:nFault
        faultResults(i).SystemID = systemIDs(i);
    end
    fprintf('Clustering complete: found %d independent fault systems.\n', max(systemIDs));
end

function P = densifyTraceECEF(f, ds_km)
% Surface trace (local frame of the fault) sampled every ds_km, in ECEF (km).
    x = f.coordsUTM(:,1) / 1000;
    y = f.coordsUTM(:,2) / 1000;
    s = [0; cumsum(hypot(diff(x), diff(y)))];
    n = max(ceil(s(end) / ds_km), 1) + 1;
    t = linspace(0, s(end), n);
    [lat, lon] = geoXY2LL(interp1(s, x, t(:)), interp1(s, y, t(:)), f.origin);
    [X, Y, Z] = geoECEF(lat, lon, 0);
    P = [X, Y, Z];
end

function dmin = minDistPointSets(P, Q)
% Minimum distance between two point sets (memory O(n): loops over the smaller one).
    if size(P,1) > size(Q,1), tmp = P; P = Q; Q = tmp; end
    d2 = inf;
    for k = 1:size(P,1)
        d2 = min(d2, min(sum((Q - P(k,:)).^2, 2)));
    end
    dmin = sqrt(d2);
end
