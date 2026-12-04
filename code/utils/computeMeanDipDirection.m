function meanDipDir = computeMeanDipDirection(cLoc)
% COMPUTEMEANDIPDIRECTION - Mean dip direction (deg, 0-360, clockwise from North).
%   cLoc : [E N] local coordinates of the trace, ALREADY reordered by
%          enforceRightHandRule. Dip direction = net trace azimuth + 90 deg
%          (right-hand rule). Same criterion as enforceRightHandRule.
% No toolbox needed.
    dE = sum(diff(cLoc(:,1)));
    dN = sum(diff(cLoc(:,2)));
    if hypot(dE, dN) < eps(max(abs(cLoc(:))))
        error('Degenerate trace (zero net displacement): dip direction undefined.');
    end
    meanDipDir = mod(atan2d(dE, dN) + 90, 360);
end
