function [dE, upd] = updateEnergyDelta(r, deltaRate, oldRate, state, invData, targets)
% UPDATEENERGYDELTA - Energy change for rate(r) += deltaRate.
% Does NOT copy or modify the state: it returns dE and the new values (upd),
% and the caller writes them into the state only if the move is accepted.
%
% Acceptance block in the SA loop:
%   if dE < 0 || rand() < exp(-dE/T)
%       localRates(idx) = oldRate + delta;
%       state.currentSR(upd.subs) = upd.newSR;
%       state.currentMFD(upd.bin) = upd.newM;
%       if ~isempty(upd.pS), state.currentPaleo(upd.pS) = upd.newP; end
%       state.S0(upd.F) = upd.S0;  state.S1(upd.F) = upd.S1;
%       state.nAct(upd.F) = upd.nA; state.eB(upd.F) = upd.eB;
%       state.totalEnergy = state.totalEnergy + dE;
%   end

    newRate = oldRate + deltaRate;

    %% 1. Slip rate: only the subsections of rupture r
    subs  = invData.rupSubs{r};
    oldSR = state.currentSR(subs);
    newSR = oldSR + invData.Dr(r) * deltaRate;
    mn = targets.minSR(subs);  mx = targets.maxSR(subs);  sd = targets.stdSR(subs);
    oldV = max(mn - oldSR, 0) + max(oldSR - mx, 0);
    newV = max(mn - newSR, 0) + max(newSR - mx, 0);
    dE = sum((newV ./ sd).^2) - sum((oldV ./ sd).^2);

    %% 2. Regional MFD: only the bin of rupture r
    b    = targets.rupBinIdx(r);
    oldM = state.currentMFD(b);
    newM = oldM + deltaRate;
    if ~isempty(targets.mfdTarget)
        t  = log10(targets.mfdTarget(b) + 1e-10);
        dE = dE + targets.weightMFD * ((log10(newM + 1e-10) - t)^2 - (log10(oldM + 1e-10) - t)^2);
    end

    %% 3. Paleoseismic: only the sites touched by rupture r
    pS = [];  newP = [];
    if ~isempty(invData.Gpaleo)
        pS = invData.rupPaleoSites{r};
        if ~isempty(pS)
            oldP = state.currentPaleo(pS);
            newP = oldP + invData.rupPaleoW{r} * deltaRate;
            tp = targets.paleoRate(pS);  sp = targets.paleoStd(pS);
            dE = dE + targets.weightPaleo * (sum(((newP - tp) ./ sp).^2) - sum(((oldP - tp) ./ sp).^2));
        end
    end

    %% 4. Local MFD: ALL faults touched by rupture r, same energy as init
    F = zeros(0, 1);  S0 = [];  S1 = [];  nA = [];  eB = [];
    if targets.useLocalMFD
        F  = invData.rupFaults{r};
        S0 = state.S0(F) + deltaRate;
        S1 = state.S1(F) + deltaRate * invData.Mw(r);
        nA = state.nAct(F) + double(newRate > invData.rateThr) - double(oldRate > invData.rateThr);
        eB = localBEnergy(S0, S1, nA, invData.faultMmin(F), targets.faultB(F), invData.dM);
        dE = dE + targets.weightLocalMFD * sum(eB - state.eB(F));
    end

    %% 5. Segmentation
    if invData.isBad(r)
        dE = dE + targets.weightSeg * deltaRate;
    end

    %% 6. L2
    dE = dE + targets.weightL2 * (newRate^2 - oldRate^2);

    upd = struct('subs', subs, 'newSR', newSR, 'bin', b, 'newM', newM, ...
                 'pS', pS, 'newP', newP, 'F', F, 'S0', S0, 'S1', S1, 'nA', nA, 'eB', eB);
end
