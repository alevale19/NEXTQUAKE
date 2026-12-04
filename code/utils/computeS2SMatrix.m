function A_S2S = computeS2SMatrix(faultResults, Global_Subsections_Data, params)
% COMPUTES2SMATRIX - Subsection-to-Subsection connectivity matrix ("bridges"
% along which a rupture can jump between different faults).
%
% GLOBAL GEOMETRY: gaps are measured between subsection top edges in ECEF
% coordinates (geoECEF), so they are correct anywhere on Earth: no UTM zones,
% no antimeridian problem, no projection distortion.
%
% Rules (unchanged):
%   1. only faults of the same SystemID are tested
%   2. for each fault pair the closest pair of strike columns is selected
%   3. inside those columns only subsections at the same depth level (D_idx)
%      are connected, if the gap <= maxGapShallow (centroid depth <= zLimit)
%      or maxGapDeep (deeper)
%
% Differences with the previous version (v.1.1.1):
%   * the gap is the true EDGE-to-EDGE distance (was the minimum of the 4
%     corner-to-corner distances, which misses T-junctions and overlaps).
%     Legacy behaviour:  params.s2sLegacyCornerDistance = true
%   * the gap is horizontal (depth ignored), as before. 3D gap:  params.s2sUse3D = true
%   * the closest columns are found with the same top-edge distance, not with centroids.

    fprintf('Building Subsection-to-Subsection (S2S) connectivity matrix...\n');

    MAX_GAP_SHALLOW = params.maxGapShallow;
    MAX_GAP_DEEP    = params.maxGapDeep;
    Z_LIMIT         = params.zLimit;
    useLegacy = isfield(params, 's2sLegacyCornerDistance') && params.s2sLegacyCornerDistance;
    use3D     = isfield(params, 's2sUse3D') && params.s2sUse3D;

    GSD  = Global_Subsections_Data;
    nTot = height(GSD);
    assert(isfield(faultResults, 'SystemID'), 'Run groupFaultSystems before computeS2SMatrix.');
    assert(isequal(unique(GSD.Fault_ID(:)), (1:numel(faultResults))'), ...
        'Fault_ID must equal the position in faultResults.');

    % Top-edge corners (1 -> 2) of every subsection in ECEF (km)
    if use3D, zTop1 = GSD.Z1_km; zTop2 = GSD.Z2_km; else, zTop1 = zeros(nTot,1); zTop2 = zeros(nTot,1); end
    [x, y, z] = geoECEF(GSD.Lat1, GSD.Lon1, zTop1);  P1 = [x, y, z];
    [x, y, z] = geoECEF(GSD.Lat2, GSD.Lon2, zTop2);  P2 = [x, y, z];

    S  = GSD.S_idx;  D = GSD.D_idx;  Zc = GSD.Z_km;
    faultSubs = accumarray(GSD.Fault_ID, (1:nTot)', [], @(v) {v});

    systemIDs     = [faultResults.SystemID];
    uniqueSystems = unique(systemIDs);
    I = zeros(0, 1);  J = zeros(0, 1);

    for s = 1:numel(uniqueSystems)
        faultsInSys = find(systemIDs == uniqueSystems(s));
        if numel(faultsInSys) < 2, continue; end

        for i = 1:numel(faultsInSys)
            for j = i+1:numel(faultsInSys)
                fidA = faultsInSys(i);  fidB = faultsInSys(j);
                idxA = faultSubs{fidA}; idxB = faultSubs{fidB};

                % --- STEP 1: closest pair of strike columns (top row, D_idx = 1) ---
                topA = idxA(D(idxA) == 1);
                topB = idxB(D(idxB) == 1);
                [IA, IB] = ndgrid(1:numel(topA), 1:numel(topB));
                ia = topA(IA(:));  ib = topB(IB(:));
                dTop = edgeGap(P1(ia,:), P2(ia,:), P1(ib,:), P2(ib,:), useLegacy);
                [dmin, k] = min(dTop);
                if dmin > max(MAX_GAP_SHALLOW, MAX_GAP_DEEP), continue; end
                bestSA = S(ia(k));  bestSB = S(ib(k));

                % --- STEP 2: connect subsections of the two columns, same depth level ---
                a = idxA(S(idxA) == bestSA);
                b = idxB(S(idxB) == bestSB);
                [tf, loc] = ismember(D(a), D(b));
                a = a(tf);  b = b(loc(tf));
                if isempty(a), continue; end

                d = edgeGap(P1(a,:), P2(a,:), P1(b,:), P2(b,:), useLegacy);
                maxGap = MAX_GAP_DEEP * ones(size(d));
                maxGap(Zc(a) <= Z_LIMIT) = MAX_GAP_SHALLOW;
                conn = d <= maxGap;

                if any(conn)
                    I = [I; a(conn)];   %#ok<AGROW>
                    J = [J; b(conn)];   %#ok<AGROW>
                    fprintf('   Connected: %s <-> %s (%d bridges, closest gap %.2f km)\n', ...
                            faultResults(fidA).Name, faultResults(fidB).Name, nnz(conn), min(d(conn)));
                end
            end
        end
    end

    A_S2S = spones(sparse([I; J], [J; I], 1, nTot, nTot));
    fprintf('S2S Matrix built. Total connections: %d\n', nnz(A_S2S) / 2);
end

function d = edgeGap(P1a, P2a, P1b, P2b, useLegacy)
% Gap between the top edge (P1a-P2a) and the top edge (P1b-P2b), row-wise.
    if useLegacy
        d11 = sqrt(sum((P1a - P1b).^2, 2));  d12 = sqrt(sum((P1a - P2b).^2, 2));
        d21 = sqrt(sum((P2a - P1b).^2, 2));  d22 = sqrt(sum((P2a - P2b).^2, 2));
        d = min([d11, d12, d21, d22], [], 2);
    else
        d = geoSegSegDist(P1a, P2a, P1b, P2b);
    end
end
