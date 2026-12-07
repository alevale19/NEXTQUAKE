function [coordsUTM, coordsWGS, utmZone] = prepareCoordinates(faultName, system)
% PREPARECOORDINATES - Loads the [lon lat] trace of a fault (WGS84, degrees).
%
%   [~, coordsWGS, ~] = prepareCoordinates(faultName, 'WGS84')
%   reads 'MainFaults_coords/<faultName>.txt' (two numeric columns: lon lat).
%
%   coordsWGS : [N x 2] = [lon lat] in degrees, lon wrapped to [-180, 180)
%               (0..360 input is accepted).
%   coordsUTM : always [] (UTM is no longer used anywhere: the model works with
%               geographic coordinates and a global projection, see geoLL2XY).
%   utmZone   : always ''. Both outputs are kept only so old calls still run.
%
% Returns empty arrays (with a warning) if the file is missing or invalid;
% processFaultDatabase turns that into an explicit error.

    coordsUTM = [];  coordsWGS = [];  utmZone = '';

    if nargin >= 2 && ~isempty(system) && ~strcmpi(system, 'WGS84')
        error('prepareCoordinates: only WGS84 lon/lat input is supported (got "%s").', system);
    end

    fullPath = fullfile('MainFaults_coords', [faultName, '.txt']);
    if ~isfile(fullPath)
        warning('Coordinates file missing for %s: %s', faultName, fullPath);
        return;
    end

    % numeric file; if it carries a header line, readmatrix skips it
    try
        data = load(fullPath);
    catch
        data = readmatrix(fullPath);
    end

    if size(data, 2) < 2
        warning('File %s has fewer than two numeric columns (lon lat).', fullPath);
        return;
    end
    data = data(:, 1:2);                                   % extra columns are ignored
    data = data(all(isfinite(data), 2), :);                % NaN/Inf rows removed

    if size(data, 1) < 2 || all(all(abs(diff(data)) < 1e-9))
        warning('Fault "%s": fewer than two valid/distinct vertices.', faultName);
        return;
    end

    % lon accepted in [-180, 360] (both conventions), lat in [-90, 90]
    if any(data(:,1) < -180 | data(:,1) > 360 | abs(data(:,2)) > 90)
        warning('Coordinates outside valid lon/lat range in file %s (columns must be: lon lat).', fullPath);
        return;
    end

    coordsWGS = [geoWrapLon(data(:,1)), data(:,2)];
end
