function All_Elementary_Ruptures = generateElementaryRuptures(faultResults, Global_Subsections_Data, params) %#ok<INUSL>
% GENERATEELEMENTARYRUPTURES - All rectangular ruptures (strike x dip windows) of every fault.
%
% Same output table as before; what changed is how it is computed:
%   * no per-rectangle table masking: areas (seismic and full) and the mean centre are rectangle sums
%     of per-fault matrices, obtained in O(1) from summed-area tables;
%   * the loops over (s2, d1, d2) are vectorised, only the s1 loop remains;
%   * Mw = a + b*log10(Area) with coefficients taken once from seismicScalingEngine (areaMwCoefficients);
%   * the aspect ratio uses the REAL cumulative length/width of the subsections (previously
%     Length/m and Width/n nominal values): the set can differ at the AR boundary;
%   * output assembled once with table(); no huge cell preallocation, no cell2table.
% Center_XYZ keeps the model-frame X_km/Y_km/Z_km of the subsections (cell column of 1x3, as before).

    AR_MAX = params.maxAspectRatio;
    MIN_SUBS = params.minSubs;
    [aMw, bMw] = areaMwCoefficients(params.faultMechanism);

    G = Global_Subsections_Data;
    faultIDs = unique(G.Fault_ID);
    nF = numel(faultIDs);
    rowsOf = accumarray(G.Fault_ID, (1:height(G))', [], @(v) {v});
    Af_all = G.Area_km2;
    As_all = G.Area_km2 .* (1 - G.Aseismicity);

    fprintf('🧱 Generating elementary ruptures for %d faults...\n', nF);

    numC  = cell(nF, 1);     % numeric chunks
    gidC  = cell(nF, 1);     % Global_IDs chunks
    discarded = 0;

    for f = 1:nF
        fid  = faultIDs(f);
        rows = rowsOf{fid};
        S = G.S_idx(rows);  D = G.D_idx(rows);
        m = max(S);  n = max(D);
        lin = sub2ind([m n], S, D);
        assert(numel(rows) == m*n && numel(unique(lin)) == m*n, ...
            'Fault %d: the subsections do not form a complete %dx%d strike x dip grid.', fid, m, n);

        GID = zeros(m, n);  GID(lin) = G.Global_ID(rows);
        Pf = satTable(placeGrid(lin, Af_all(rows), m, n));
        Ps = satTable(placeGrid(lin, As_all(rows), m, n));
        Px = satTable(placeGrid(lin, G.X_km(rows), m, n));
        Py = satTable(placeGrid(lin, G.Y_km(rows), m, n));
        Pz = satTable(placeGrid(lin, G.Z_km(rows), m, n));

        Ls = accumarray(S, G.Length_km(rows), [m 1], @mean);
        Ws = accumarray(D, G.Width_km(rows),  [n 1], @mean);
        cumL = [0; cumsum(Ls)];
        cumW = [0; cumsum(Ws)];

        % all (d1,d2) pairs with d2>=d1, ordered by d1 then d2 (same order as the old loops)
        [D2g, D1g] = ndgrid(1:n, 1:n);
        keepD = D2g >= D1g;
        Dp1 = D1g(keepD);  Dp2 = D2g(keepD);
        nDp = numel(Dp1);

        chunkN = cell(m, 1);  chunkG = cell(m, 1);
        for s1 = 1:m
            [K, S2] = ndgrid(1:nDp, s1:m);
            K = K(:);  S2 = S2(:);
            d1 = Dp1(K);  d2 = Dp2(K);
            Ns = S2 - s1 + 1;  Nd = d2 - d1 + 1;

            ok = (Ns .* Nd) >= MIN_SUBS;                         % filter 1: minimum size
            Len = cumL(S2 + 1) - cumL(s1);
            Wid = cumW(d2 + 1) - cumW(d1);
            arOK = max(Len ./ Wid, Wid ./ Len) <= AR_MAX;        % filter 2: aspect ratio (real dimensions)
            discarded = discarded + nnz(ok & ~arOK);
            kp = ok & arOK;
            if ~any(kp), continue; end

            S2 = S2(kp);  d1 = d1(kp);  d2 = d2(kp);  nk = numel(S2);
            Aseis = rectSum(Ps, s1, S2, d1, d2);
            Afull = rectSum(Pf, s1, S2, d1, d2);
            cnt   = (S2 - s1 + 1) .* (d2 - d1 + 1);
            cx = rectSum(Px, s1, S2, d1, d2) ./ cnt;
            cy = rectSum(Py, s1, S2, d1, d2) ./ cnt;
            cz = rectSum(Pz, s1, S2, d1, d2) ./ cnt;
            Mw = aMw + bMw * log10(Aseis);

            chunkN{s1} = [repmat(fid, nk, 1), repmat(s1, nk, 1), S2, d1, d2, Aseis, Afull, Mw, cx, cy, cz];
            gc = cell(nk, 1);
            for j = 1:nk
                blk = GID(s1:S2(j), d1(j):d2(j));
                gc{j} = blk(:);
            end
            chunkG{s1} = gc;
        end
        numC{f} = vertcat(chunkN{:});
        gidC{f} = vertcat(chunkG{:});
    end

    NUM = vertcat(numC{:});
    GIDS = vertcat(gidC{:});
    nTot = size(NUM, 1);

    if nTot == 0
        All_Elementary_Ruptures = table('Size', [0 11], ...
            'VariableTypes', {'double','double','double','double','double','double','double','double','double','cell','cell'}, ...
            'VariableNames', {'Rupture_ID','Fault_ID','S1','S2','D1','D2','Area','Area_Full','Mw','Global_IDs','Center_XYZ'});
        fprintf('⚠️ No elementary ruptures generated.\n');
        return;
    end

    All_Elementary_Ruptures = table((1:nTot)', NUM(:,1), NUM(:,2), NUM(:,3), NUM(:,4), NUM(:,5), ...
        NUM(:,6), NUM(:,7), NUM(:,8), GIDS, num2cell(NUM(:,9:11), 2), ...
        'VariableNames', {'Rupture_ID','Fault_ID','S1','S2','D1','D2','Area','Area_Full','Mw','Global_IDs','Center_XYZ'});

    fprintf('✅ Generated %d elementary ruptures. (Discarded %d for Aspect Ratio)\n', nTot, discarded);
end

%% ------------------------------------------------------------------
function A = placeGrid(lin, v, m, n)
    A = zeros(m, n);
    A(lin) = v;
end

function P = satTable(A)
% Summed-area table with a zero first row/column: P(i+1,j+1) = sum(A(1:i,1:j)).
    P = zeros(size(A, 1) + 1, size(A, 2) + 1);
    P(2:end, 2:end) = cumsum(cumsum(A, 1), 2);
end

function r = rectSum(P, s1, s2, d1, d2)
% Sum of A(s1:s2, d1:d2); s1 scalar, s2/d1/d2 column vectors of equal length.
    sz = size(P);
    n = numel(s2);
    r1 = repmat(s1, n, 1);
    r = P(sub2ind(sz, s2 + 1, d2 + 1)) - P(sub2ind(sz, r1, d2 + 1)) ...
      - P(sub2ind(sz, s2 + 1, d1))     + P(sub2ind(sz, r1, d1));
end
