function e = localBEnergy(S0, S1, nAct, mMin, bT, dM)
% LOCALBENERGY - Energy of the local b-value constraint, vectorized over faults.
%   S0   : sum of rates of the ruptures touching the fault        [nF x 1]
%   S1   : sum of rate*Mw                                          [nF x 1]
%   nAct : number of active ruptures (rate > threshold)            [nF x 1]
%   mMin : minimum Mw among the ruptures touching the fault        [nF x 1]
%   bT   : target b-value (NaN = no constraint on that fault)      [nF x 1]
%   dM   : magnitude bin width (Aki bin correction)
%
% Used by BOTH initEnergyState and updateEnergyDelta, so the full energy and
% the incremental energy can never diverge.
    e  = zeros(size(S0));
    ok = (nAct > 2) & (S0 > 0) & ~isnan(bT) & ~isnan(mMin);
    if ~any(ok), return; end
    meanM = S1(ok) ./ S0(ok);
    denom = max(meanM - (mMin(ok) - dM/2), 1e-6);   % Aki (1965) with bin correction
    b     = log10(exp(1)) ./ denom;
    b     = min(max(b, 0.1), 2.0);                   % cap
    e(ok) = (b - bT(ok)).^2;
end
