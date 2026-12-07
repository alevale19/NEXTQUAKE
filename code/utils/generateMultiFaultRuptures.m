function All_Final_Ruptures = generateMultiFaultRuptures(All_Elementary_Ruptures, Global_Subsections_Data, A_S2S, params)
% GENERATEMULTIFAULTRUPTURES - Multi-fault ruptures by Core-Tapering expansion (same rules as before):
%   * start from every elementary rupture of every fault;
%   * hop to a neighbour fault only if the current rupture contains a source subsection of the bridge;
%   * OPTION A (terminal): any elementary rupture of the neighbour that contains a target subsection and
%     whose dip range overlaps the dip range of the current fault -> emitted;
%   * OPTION B (internal): the largest elementary rupture of the neighbour ("link") if it contains a target
%     subsection -> recursion from there;
%   * Mw pruning with params.maxMw; every fault is visited at most once per path.
%
% What changed (output identical to the previous version):
%   * everything that depends only on (fault, neighbour) is pre-computed once: which elementary ruptures
%     contain a bridge source / target subsection, dip ranges, link rupture;
%   * the recursion works on plain numeric vectors (no tables, no ismember/intersect/unique per call);
%   * Mw = a + b*log10(Area) with coefficients from areaMwCoefficients;
%   * results are stored with capacity doubling instead of being passed by value through the recursion;
%   * the final Global_IDs are rebuilt from the elementary ruptures only for the unique ruptures;
%   * dedup by the sorted elementary IDs on a padded matrix (no string keys).
% Optional: params.maxMultiRuptures (default Inf) stops the search when that many raw ruptures exist.

    G = Global_Subsections_Data;
    E = All_Elementary_Ruptures;
    faultIDs = sort(unique(G.Fault_ID));
    nF = numel(faultIDs);
    assert(isequal(faultIDs(:), (1:nF)'), 'Fault_ID must be 1..nFaults (it is used as an index).');

    [aMw, bMw] = areaMwCoefficients(params.faultMechanism);
    maxMw = params.maxMw;
    maxRaw = Inf;
    if isfield(params, 'maxMultiRuptures') && ~isempty(params.maxMultiRuptures)
        maxRaw = params.maxMultiRuptures;
    end

    % ---- per-fault vectors of the elementary ruptures ----
    eID = cell(nF, 1); eArea = cell(nF, 1);
    eS1 = cell(nF, 1); eS2 = cell(nF, 1); eD1 = cell(nF, 1); eD2 = cell(nF, 1);
    fullIdx = zeros(nF, 1);
    for f = 1:nF
        k = find(E.Fault_ID == f);
        eID{f} = E.Rupture_ID(k);   eArea{f} = E.Area(k);
        eS1{f} = E.S1(k); eS2{f} = E.S2(k); eD1{f} = E.D1(k); eD2{f} = E.D2(k);
        if ~isempty(k), [~, fullIdx(f)] = max(eArea{f}); end   % first maximum, like max()
    end

    % ---- subsection -> (strike, dip) lookup ----
    S_of = zeros(max(G.Global_ID), 1);  D_of = S_of;
    S_of(G.Global_ID) = G.S_idx;
    D_of(G.Global_ID) = G.D_idx;

    % ---- 1. F2F connectivity grouped by (fault a, fault b) ----
    B = (A_S2S ~= 0);
    B = B | B.';
    [ia, ib] = find(B);
    fa = G.Fault_ID(ia);  fb = G.Fault_ID(ib);
    diff = fa ~= fb;
    ia = ia(diff); ib = ib(diff); fa = fa(diff); fb = fb(diff);

    srcHit  = cell(nF, nF);      % logical per elementary rupture of a: contains a bridge source
    cand    = cell(nF, nF);      % indices of elementary ruptures of b that contain a bridge target
    fullOK  = false(nF, nF);     % link rupture of b contains a bridge target
    nbr     = cell(nF, 1);
    hasPair = false(nF, nF);

    if ~isempty(ia)
        key = fa + (fb - 1) * nF;
        [uk, ~, ic] = unique(key);
        grp = accumarray(ic, (1:numel(key))', [], @(v) {v});
        for q = 1:numel(uk)
            sel = grp{q};
            a = fa(sel(1));  b = fb(sel(1));
            hasPair(a, b) = true;
            if isempty(eID{a}), srcHit{a, b} = false(0, 1); else, srcHit{a, b} = rectHit(a, ia(sel)); end
            if isempty(eID{b})
                cand{a, b} = zeros(0, 1);
            else
                hb = rectHit(b, ib(sel));
                cand{a, b} = find(hb);
                fullOK(a, b) = hb(fullIdx(b));
            end
        end
    end
    for a = 1:nF, nbr{a} = find(hasPair(a, :)); end

    % ---- link report ----
    nTrue = 0; partial = [];
    for f = 1:nF
        if fullIdx(f) == 0, continue; end
        rowsF = G.Fault_ID == f;
        if eD1{f}(fullIdx(f)) == min(G.D_idx(rowsF)) && eD2{f}(fullIdx(f)) == max(G.D_idx(rowsF))
            nTrue = nTrue + 1;
        else
            partial(end+1) = f; %#ok<AGROW>
        end
    end
    fprintf('🔗 Multi-fault links: %d true full-dip, %d partial in dip (AR=%g).\n', nTrue, numel(partial), params.maxAspectRatio);
    for k = 1:numel(partial)
        fname = G.FaultName{find(G.Fault_ID == partial(k), 1)};
        fprintf('     - Fault_ID %d (%s): link = largest surviving rupture, NOT full-dip.\n', partial(k), char(string(fname)));
    end

    % ---- 2. search ----
    cap  = 100000;
    outE = cell(cap, 1);
    outA = zeros(cap, 1);
    nOut = 0;
    stopFlag = false;

    fprintf('🚀 Starting Optimized Core-Tapering Expansion...\n');
    for f = 1:nF
        if mod(f, 5) == 0 || f == 1
            fprintf('   ...processing fault %d of %d (Current count: %d)\n', f, nF, nOut);
        end
        for r = 1:numel(eID{f})
            expand(f, r, eArea{f}(r), eID{f}(r), f);
            if stopFlag, break; end
        end
        if stopFlag
            warning('generateMultiFaultRuptures: stopped at params.maxMultiRuptures = %g raw ruptures.', maxRaw);
            break;
        end
    end

    % ---- 3. finalise & unique ----
    if nOut == 0
        All_Final_Ruptures = table();
        fprintf('⚠️ No ruptures generated.\n');
        return;
    end
    Ecell = outE(1:nOut);
    lens = cellfun(@numel, Ecell);
    M = zeros(nOut, max(lens));
    for L = unique(lens(:))'
        rr = find(lens == L);
        M(rr, 1:L) = sort(vertcat(Ecell{rr}), 2);
    end
    [~, u] = unique(M, 'rows', 'stable');
    nU = numel(u);

    rowOf = zeros(max(E.Rupture_ID), 1);
    rowOf(E.Rupture_ID) = (1:height(E))';
    elemG = E.Global_IDs;
    GL = cell(nU, 1);
    for k = 1:nU
        parts = elemG(rowOf(Ecell{u(k)}));
        GL{k} = sort(vertcat(parts{:}));     % fault subsections are disjoint -> no unique() needed
    end
    Area = outA(u);
    All_Final_Ruptures = table((1:nU)', Ecell(u), Area, aMw + bMw * log10(Area), GL, ...
        'VariableNames', {'Rupture_ID', 'Elementary_IDs', 'Area', 'Mw', 'Global_IDs'});
    fprintf('✅ Done. Generated %d unique ruptures (Mw filtered, Dip-aligned).\n', nU);

    % =================== nested helpers (share the workspace above) ===================
    function h = rectHit(qf, subs)
        % elementary ruptures of fault qf that contain at least one of the subsections 'subs'
        qs = S_of(subs);  qd = D_of(subs);
        qu = unique([qs(:), qd(:)], 'rows');
        h = false(numel(eID{qf}), 1);
        for qk = 1:size(qu, 1)
            h = h | (eS1{qf} <= qu(qk,1) & qu(qk,1) <= eS2{qf} & eD1{qf} <= qu(qk,2) & qu(qk,2) <= eD2{qf});
        end
    end

    function expand(qa, qra, qarea, qe, qpath)
        % qa: current (last) fault; qra: its rupture index; locals are prefixed q (shared workspace!)
        if stopFlag, return; end
        if aMw + bMw * log10(qarea) > maxMw, return; end
        qnb = nbr{qa};
        for qi = 1:numel(qnb)
            qb = qnb(qi);
            if any(qpath == qb), continue; end
            if ~srcHit{qa, qb}(qra), continue; end

            % OPTION A: terminal
            qc = cand{qa, qb};
            if ~isempty(qc)
                qc = qc(max(eD1{qb}(qc), eD1{qa}(qra)) <= min(eD2{qb}(qc), eD2{qa}(qra)));
                if ~isempty(qc)
                    qA2 = qarea + eArea{qb}(qc);
                    qk = (aMw + bMw * log10(qA2)) <= maxMw;
                    qc = qc(qk);  qA2 = qA2(qk);
                    for qj = 1:numel(qc)
                        nOut = nOut + 1;
                        if nOut > numel(outA)
                            outA(2 * numel(outA), 1) = 0;
                            outE{2 * numel(outE)} = [];
                        end
                        outE{nOut} = [qe, eID{qb}(qc(qj))];
                        outA(nOut) = qA2(qj);
                    end
                    if nOut >= maxRaw, stopFlag = true; return; end
                end
            end

            % OPTION B: internal (link rupture)
            if fullOK(qa, qb)
                qf = fullIdx(qb);
                expand(qb, qf, qarea + eArea{qb}(qf), [qe, eID{qb}(qf)], [qpath, qb]);
                if stopFlag, return; end
            end
        end
    end
end
