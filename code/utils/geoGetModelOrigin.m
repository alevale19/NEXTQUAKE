function mo = geoGetModelOrigin(faultResults, subsectionData)
% GEOGETMODELORIGIN - Model-wide origin [lat0 lon0] used by the plots.
% Order of preference: faultResults(1).modelOrigin, subsectionData.Properties.UserData.modelOrigin,
% otherwise recomputed from all fault traces (older catalogues).
    mo = [];
    if ~isempty(faultResults) && isfield(faultResults, 'modelOrigin') && ~isempty(faultResults(1).modelOrigin)
        mo = faultResults(1).modelOrigin;
    elseif nargin >= 2 && istable(subsectionData) && isstruct(subsectionData.Properties.UserData) ...
            && isfield(subsectionData.Properties.UserData, 'modelOrigin')
        mo = subsectionData.Properties.UserData.modelOrigin;
    end
    if isempty(mo)
        allLL = vertcat(faultResults.coordsWGS);          % [lon lat]
        mo = geoOrigin(allLL(:,2), allLL(:,1));
    end
end
