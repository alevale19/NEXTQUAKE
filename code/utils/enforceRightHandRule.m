function [cLoc, cWGS, flipped] = enforceRightHandRule(cLoc, cWGS, strike, faultName)
% ENFORCERIGHTHANDRULE - Orders the trace so that the fault dips to the RIGHT
% of the digitising direction (strike convention).
%   cLoc : [E N] local coordinates (any consistent unit)
%   cWGS : [lon lat], reordered together with cLoc
%   flipped : true if the trace order was reversed
% No toolbox needed (works in the local Cartesian frame).
    flipped = false;
    if nargin < 4, faultName = '?'; end

    if isempty(strike) || ~isfinite(strike)
        warning('Fault "%s": invalid Strike, trace order left unchanged.', faultName);
        return;
    end

    dE = cLoc(end,1) - cLoc(1,1);
    dN = cLoc(end,2) - cLoc(1,2);
    azTrace = mod(atan2d(dE, dN), 360);          % azimuth of the net trace direction

    d1 = abs(mod(azTrace - strike + 180, 360) - 180);   % misfit if kept
    d2 = 180 - d1;                                       % misfit if flipped

    % --- diagnostics ---
    if min(d1, d2) > 30
        warning('Fault "%s": Strike (%.0f deg) differs %.0f deg from the trace azimuth (%.0f deg). Check the database.', ...
                faultName, strike, min(d1,d2), azTrace);
    elseif abs(d1 - 90) < 15
        warning('Fault "%s": trace nearly perpendicular to Strike, orientation ambiguous.', faultName);
    end
    segLen = sum(hypot(diff(cLoc(:,1)), diff(cLoc(:,2))));
    if segLen > 0 && hypot(dE, dN) / segLen < 0.5
        warning('Fault "%s": strongly curved trace (end-to-end/length = %.2f), orientation decision unreliable.', ...
                faultName, hypot(dE, dN) / segLen);
    end

    if d1 > 90
        cLoc = flipud(cLoc);
        cWGS = flipud(cWGS);
        flipped = true;
    end
end
