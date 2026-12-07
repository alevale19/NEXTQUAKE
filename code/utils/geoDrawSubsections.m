function geoDrawSubsections(ax, PX, PY, vals, cmap, lims)
% GEODRAWSUBSECTIONS - Draws all subsection polygons at once, coloured by vals.
%   PX, PY : 4 x N corner coordinates (longitude already unwrapped with geoUnwrapLon)
%   vals   : N values (NaN -> light grey)
%   cmap   : colormap, lims : [lo hi] colour limits
% Faces/Vertices form: unambiguous for any number of polygons and much faster than
% one patch call per subsection.
    hold(ax, 'on');
    vals = vals(:);
    isn  = isnan(vals);
    if any(isn)
        [V, F] = quadMesh(PX(:, isn), PY(:, isn));
        patch(ax, 'Faces', F, 'Vertices', V, 'FaceColor', [0.85 0.85 0.85], ...
              'EdgeColor', 'k', 'EdgeAlpha', 0.2, 'LineWidth', 0.3);
    end
    if any(~isn)
        [V, F] = quadMesh(PX(:, ~isn), PY(:, ~isn));
        patch(ax, 'Faces', F, 'Vertices', V, 'FaceVertexCData', vals(~isn), ...
              'FaceColor', 'flat', 'CDataMapping', 'scaled', ...
              'EdgeColor', 'k', 'EdgeAlpha', 0.3, 'LineWidth', 0.4);
    end
    colormap(ax, cmap);
    if numel(lims) == 2 && lims(2) > lims(1), clim(ax, lims); end
end

function [V, F] = quadMesh(X, Y)
    n = size(X, 2);
    V = [X(:), Y(:)];
    F = reshape(1:4 * n, 4, n)';
end
