function invData = addInversionAuxData(invData, GSD, params)
% ADDINVERSIONAUXDATA - Precomputes per-rupture lookup lists so that the SA
% energy update is really O(size of the rupture) and not O(all ruptures).
%
% Call at the END of prepareInversionData, once invData.Gsr, .Mw, .Gpaleo,
% .badRupIdx and .numRuptures exist:
%       invData = addInversionAuxData(invData, GSD, params);
%
% Adds: rupSubs, rupFaults, faultRuptureIndices (ordered by Fault_ID),
%       faultMmin, faultNames, dM, rateThr, isBad, rupPaleoSites, rupPaleoW.

    numR = invData.numRuptures;
    assert(isequal(GSD.Global_ID(:), (1:height(GSD))'), ...
        'Global_ID must equal the row index in subsectionData.');

    % Binary rupture-to-subsection matrix (duplicated IDs would sum to 2)
    invData.Gsr = spones(invData.Gsr);

    % --- subsections of each rupture ---
    [ri, ci] = find(invData.Gsr);
    invData.rupSubs = accumarray(ri, ci, [numR 1], @(x){x});

    % --- faults touched by each rupture (Fault_ID order, NOT alphabetical) ---
    faultOfSub = GSD.Fault_ID(:);
    nF = max(faultOfSub);
    rf = cellfun(@(s) unique(faultOfSub(s)), invData.rupSubs, 'UniformOutput', false);
    invData.rupFaults = rf;

    cnt = cellfun(@numel, rf);
    rr  = repelem((1:numR)', cnt);
    ff  = vertcat(rf{:});
    invData.faultRuptureIndices = accumarray(ff, rr, [nF 1], @(x){sort(x)});

    [~, first] = unique(faultOfSub, 'first');
    invData.faultNames = GSD.FaultName(first);

    assert(numel(invData.faultRuptureIndices) == numel(invData.faultNames), ...
        'faultRuptureIndices and faultNames must share the same Fault_ID indexing.');

    % --- minimum magnitude per fault (for the b-value estimator) ---
    Mw = invData.Mw(:);
    invData.faultMmin = nan(nF, 1);
    for f = 1:nF
        idx = invData.faultRuptureIndices{f};
        if ~isempty(idx), invData.faultMmin(f) = min(Mw(idx)); end
    end

    [~, first] = unique(faultOfSub, 'first');
    invData.faultNames = GSD.FaultName(first);

    invData.dM      = params.mag_delta;
    invData.rateThr = params.rateThr;            % "active rupture" threshold

    % --- segmentation flag ---
    invData.isBad = false(numR, 1);
    if ~isempty(invData.badRupIdx), invData.isBad(invData.badRupIdx) = true; end

    % paleo sites per rupture (weights include visibility probability) ---
    if ~isempty(invData.Gpaleo)
        [pr, pc, pw] = find(invData.Gpaleo);
        [pr, k] = sort(pr);
        pc = pc(k);
        pw = pw(k);
        grpIdx = accumarray(pr, (1:numel(pr))', [numR 1], @(x){x});
        invData.rupPaleoSites = cellfun(@(idx) pc(idx), grpIdx, 'UniformOutput', false);
        invData.rupPaleoW     = cellfun(@(idx) pw(idx), grpIdx, 'UniformOutput', false);
    else
        invData.rupPaleoSites = cell(numR, 1);
        invData.rupPaleoW     = cell(numR, 1);
    end
end
