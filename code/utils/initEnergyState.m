function state = initEnergyState(rates, invData, targets)
% INITENERGYSTATE - Full (non-incremental) energy and all state vectors.
% Requires invData fields produced by addInversionAuxData and the targets
% fields faultB / useLocalMFD produced by setupInversionTargets.

    assert(isfield(invData, 'rupSubs') && isfield(targets, 'faultB'), ...
        'Run addInversionAuxData (prepareInversionData) and setupInversionTargets first.');
    rates = rates(:);

    w = [targets.weightMFD, targets.weightL2, targets.weightPaleo, targets.weightLocalMFD, targets.weightSeg];
    assert(all(isfinite(w)), ...
        'A weight in targets is NaN/Inf (empty GUI field?). Empty weights must be 0.');

    %% 1. Slip rate (box constraint, normalised by stdSR)
    state.currentSR = invData.Gsr' * (rates .* invData.Dr(:));
    viol = max(targets.minSR(:) - state.currentSR, 0) + max(state.currentSR - targets.maxSR(:), 0);
    state.energySR = sum((viol ./ targets.stdSR(:)).^2);

    %% 2. Regional MFD (incremental rates per bin, log10 misfit)
    % The `1e-10` floor in d prevents log10(0) when a bin has zero rate, 
    % but an empty bin (`currentMFD = 0`) against a target such as 10^-4 yields (-10 - (-4))^2 = 36 before weighting 
    % --> a large penalty with zero local sensitivity until a rupture with nonzero rate enters that bin.
    nB = numel(targets.mfdBins);
    if ~isempty(targets.mfdTarget)
        state.currentMFD = accumarray(targets.rupBinIdx(:), rates, [nB 1]);
        d = log10(state.currentMFD + 1e-10) - log10(targets.mfdTarget(:) + 1e-10);
        state.energyMFD = targets.weightMFD * sum(d.^2);
    else
        state.currentMFD = zeros(nB, 1);
        state.energyMFD  = 0;
    end

    %% 3. Paleoseismic
    if ~isempty(invData.Gpaleo)
        state.currentPaleo = full(invData.Gpaleo' * rates);
        d = (state.currentPaleo - targets.paleoRate(:)) ./ targets.paleoStd(:);
        state.energyPaleo = targets.weightPaleo * sum(d.^2);
    else
        state.currentPaleo = [];
        state.energyPaleo  = 0;
    end

    %% 4. Local MFD (b-value per fault) via sufficient statistics
    nF = numel(invData.faultRuptureIndices);
    state.S0 = zeros(nF, 1);  state.S1 = zeros(nF, 1);
    state.nAct = zeros(nF, 1);  state.eB = zeros(nF, 1);
    for f = 1:nF
        idx = invData.faultRuptureIndices{f};
        if isempty(idx), continue; end
        r_f = rates(idx);
        state.S0(f)   = sum(r_f);
        state.S1(f)   = sum(r_f .* invData.Mw(idx));
        state.nAct(f) = nnz(r_f > invData.rateThr);
    end
    if targets.useLocalMFD
        state.eB = localBEnergy(state.S0, state.S1, state.nAct, ...
                                invData.faultMmin, targets.faultB, invData.dM);
        state.energyLocalMFD = targets.weightLocalMFD * sum(state.eB);
    else
        state.energyLocalMFD = 0;
    end

    %% 5. Segmentation
    state.energySeg = 0;
    if any(invData.isBad)
        state.energySeg = targets.weightSeg * sum(rates(invData.isBad));
    end

    %% 6. L2 regularisation
    state.energyL2 = targets.weightL2 * sum(rates.^2);

    %% Total
    state.totalEnergy = state.energySR + state.energyMFD + state.energyPaleo + ...
                        state.energyLocalMFD + state.energySeg + state.energyL2;
end
