function [a, b] = areaMwCoefficients(mech)
% AREAMWCOEFFICIENTS - Coefficients of the Area -> Mw scaling: Mw = a + b*log10(Area_km2).
% seismicScalingEngine('Area2Mw') is a linear function of log10(A) for every mechanism (it is the mean of
% linear relations), so it is evaluated twice here instead of once per rupture / per recursion call.
% The linearity is checked on a third point; if the engine ever becomes non-linear this fails loudly.
    a = seismicScalingEngine(1,  'Area2Mw', mech);
    b = seismicScalingEngine(10, 'Area2Mw', mech) - a;
    t = seismicScalingEngine(100, 'Area2Mw', mech);
    assert(abs(t - (a + 2*b)) < 1e-9, ...
        'areaMwCoefficients: Area2Mw is not linear in log10(Area) for mechanism "%s".', string(mech));
end
