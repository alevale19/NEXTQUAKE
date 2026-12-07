function plotInversionAnalysisMaps(outputs, faultResults, subsectionData, invData, bestRates, params, targets)
% PLOTINVERSIONANALYSISMAPS - Spatial hazard visualisations in LONGITUDE / LATITUDE.
%  1. Geological target mean slip rates         (fault traces)
%  2. Mean return periods                        (fault traces)
%  3. Poisson probabilities                      (fault traces)
%  4. BPT time-dependent probabilities           (fault traces)
%  5. Probability gain                           (subsection patches)
%  6. Participation rate and ensemble CoV        (subsection patches)
%  7. Subsection probabilities, Poisson vs BPT   (subsection patches, log10)
%
% GLOBAL: all axes are geographic degrees. Faults crossing the antimeridian are drawn
% continuously (geoUnwrapLon around the model origin) and the longitude ticks are wrapped
% back to [-180, 180]. The aspect ratio is corrected for latitude (geoSetMapAxes).
% Subsection polygons come from subsectionData (Lon1..4, Lat1..4): no GlobalSubIndices needed.

    if nargin < 7, params = struct(); end
    if isfield(params, 'forTwind'),   forecastWindow = params.forTwind;   else, forecastWindow = 30; end
    if isfield(params, 'forecastMw'), Mw_limit       = params.forecastMw; else, Mw_limit = 6;       end

    numFaults      = numel(faultResults);
    numSubsections = height(subsectionData);

    % ---- geographic frame -------------------------------------------------
    if isfield(faultResults, 'modelOrigin') && ~isempty(faultResults(1).modelOrigin)
        mo = faultResults(1).modelOrigin;
    else
        allLL = vertcat(faultResults.coordsWGS);                  % [lon lat]
        mo = geoOrigin(allLL(:,2), allLL(:,1));
    end
    lat0 = mo(1);  lon0 = mo(2);
    UL = @(lon) geoUnwrapLon(lon, lon0);

    % subsection polygons, 4 x N (corner order 1-2-3-4 is the polygon order)
    PX = UL([subsectionData.Lon1, subsectionData.Lon2, subsectionData.Lon3, subsectionData.Lon4]');
    PY = [subsectionData.Lat1, subsectionData.Lat2, subsectionData.Lat3, subsectionData.Lat4]';

    % ---- pre-computed values from the output engine -----------------------
    faultParticipationRate = outputs.Faults.ParticipationRate;
    faultPoissonProb       = outputs.Faults.PoissonProb;
    faultBPTProb           = outputs.Faults.BPT_TimeDependentProb;
    subPoissonProb         = outputs.Subsections.PoissonProb;
    subBPTProb             = outputs.Subsections.BPT_TimeDependentProb;
    subGain                = outputs.Subsections.Gain;
    
    if ismember('ParticipationRate_MwLim', outputs.Subsections.Properties.VariableNames)
        subParticipationRate = outputs.Subsections.ParticipationRate_MwLim;
    elseif isstruct(bestRates) && isfield(bestRates, 'mean') && isfield(invData, 'Gsr') && isfield(invData, 'Mw')
        mwMask = invData.Mw(:) >= Mw_limit;
        subParticipationRate = ((invData.Gsr(mwMask, :) > 0)' * bestRates.mean(:))';
        subParticipationRate = subParticipationRate(:);
    else
        subParticipationRate = outputs.Subsections.ParticipationRate;
    end

    parentReturnPeriod = 1 ./ faultParticipationRate;
    parentReturnPeriod(faultParticipationRate == 0) = NaN;

    fprintf('Generating Spatial Analysis Maps (Mw >= %.1f, Forecast Window = %d years)...\n', Mw_limit, forecastWindow);

    % =====================================================================
    % MAP 1: GEOLOGICAL TARGET SLIP RATES (per-subsection)
    % =====================================================================
    figure('Name', 'Target Slip Rates', 'Color', 'w');
    ax = axes;
    cmapSR = flipud(hot(256));

    hasTargets = isstruct(targets) && isfield(targets, 'minSR') && isfield(targets, 'maxSR') && ...
                 numel(targets.minSR) == numSubsections && numel(targets.maxSR) == numSubsections;

    if hasTargets
        % Imposta srScale = 1000 se minSR/maxSR sono in m/yr, oppure 1 se già in mm/yr
        srScale = 1000;
        subTargetSR = 0.5 * (targets.minSR(:) + targets.maxSR(:)) * srScale;
        subTargetSR(~isfinite(subTargetSR) | subTargetSR < 0) = NaN;
        [lo, hi] = safeRange(subTargetSR, 0, 1);
        drawSubsections(ax, PX, PY, subTargetSR, cmapSR, [lo hi]);
        title(ax, 'Target Slip Rate per Subsection (mean)');
    else
        warning('targets with minSR and maxSR not provided for Map 1.');
        [lo, hi] = safeRange([], 0, 1);
        drawSubsections(ax, PX, PY, nan(numSubsections, 1), cmapSR, [lo hi]);
        title(ax, 'Effective Target Slip Rate (Unavailable)');
    end

    cb = colorbar(ax);  ylabel(cb, 'Target Mean Slip Rate [mm/yr]');
    xlabel(ax, 'Longitude (°)');  ylabel(ax, 'Latitude (°)');
    geoSetMapAxes(ax, lat0);

    % =====================================================================
    % MAP 2: RETURN PERIOD (parent fault level)
    % =====================================================================
    figure('Name', 'Return Period', 'Color', 'w');
    ax = axes; hold(ax, 'on');
    validTR = parentReturnPeriod(~isnan(parentReturnPeriod) & isfinite(parentReturnPeriod));
    for i = 1:numFaults
        f = faultResults(i);  x = UL(f.coordsWGS(:,1));  y = f.coordsWGS(:,2);
        tr = parentReturnPeriod(i);
        if ~isnan(tr) && isfinite(tr)
            z = repmat(tr, size(x));
            patch(ax, [x; NaN], [y; NaN], [z; NaN], 'FaceColor', 'none', ...
                  'EdgeColor', 'flat', 'LineWidth', 3, 'CData', [z; NaN]);
            text(ax, x(1), y(1), sprintf(' T_r: %.0f y', tr), 'FontSize', 7, 'Interpreter', 'tex');
        else
            plot(ax, x, y, ':', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.5);
        end
    end
    colormap(ax, jet(256));
    if ~isempty(validTR)
        [lo, hi] = safeRange(validTR, 1, 10);
        clim(ax, [lo hi]);  set(ax, 'ColorScale', 'log');
    end
    cb = colorbar(ax);  ylabel(cb, 'Return Period T_r (Years)', 'Interpreter', 'tex');
    title(ax, 'Long-Term Parent-Fault Participation Return Period');
    xlabel(ax, 'Longitude (°)');  ylabel(ax, 'Latitude (°)');
    geoSetMapAxes(ax, lat0);

    % =====================================================================
    % MAP 3 / 4: POISSON AND BPT PROBABILITY (parent fault level, shared scale)
    % =====================================================================
    probStep = 0.02;
    active = faultParticipationRate > 0;
    commonMaxProb = max([faultPoissonProb(active); faultBPTProb(active)]);
    if isempty(commonMaxProb) || commonMaxProb == 0, commonMaxProb = probStep; end
    commonMaxProb = min(ceil(commonMaxProb / probStep) * probStep, 1);
    probTicks = 0:probStep:commonMaxProb;
    sharedCmap = parula(256);

    probMap(sprintf('Poisson Probability %dy', forecastWindow), faultPoissonProb, 'P_p', ...
            sprintf('%d-Year Poisson Probability (Mw \\geq %.1f)', forecastWindow, Mw_limit));
    probMap(sprintf('BPT Time-Dependent Probability %dy', forecastWindow), faultBPTProb, 'P_{BPT}', ...
            sprintf('%d-Year BPT Time-Dependent Probability (Mw \\geq %.1f)', forecastWindow, Mw_limit));

    % =====================================================================
    % MAP 5: PROBABILITY GAIN (subsection patches)
    % =====================================================================
    figure('Name', 'Subsection Probability Gain Map', 'Color', 'w');
    ax = axes;
    validGain = subGain(isfinite(subGain));
    if isempty(validGain)
        lo = 0.5; hi = 1.5;
    else
        lo = min(min(validGain), 0.9);
        hi = max(max(validGain), 1.1);
        if (hi - lo) < 1e-3
            mid = 0.5 * (lo + hi);
            lo = mid - 0.05;
            hi = mid + 0.05;
        end
    end
    drawSubsections(ax, PX, PY, subGain(:), jet(256), [lo hi]);
    cb = colorbar(ax);  ylabel(cb, 'Probability Gain (G)');
    title(ax, sprintf('Subsection Probability Gain (Mw \\geq %.1f; %d-year forecast)', Mw_limit, forecastWindow));
    xlabel(ax, 'Longitude (°)');  ylabel(ax, 'Latitude (°)');
    geoSetMapAxes(ax, lat0);

    % =====================================================================
    % MAP 6: PARTICIPATION RATE (log10) AND ENSEMBLE CoV
    % =====================================================================
    hasEnsembleCoV = false;
    subCoV = zeros(numSubsections, 1);
    if isstruct(bestRates) && isfield(bestRates, 'matrix') && isfield(invData, 'Gsr')
        mwMask = invData.Mw(:) >= Mw_limit;
        subRateMatrix = (invData.Gsr(mwMask, :) > 0)' * bestRates.matrix(mwMask, :);
        subMean = mean(subRateMatrix, 2);
        subCoV  = std(subRateMatrix, 0, 2) ./ subMean;
        subCoV(subMean <= 0 | ~isfinite(subCoV)) = NaN;
        hasEnsembleCoV = true;
    end

    figure('Name', 'Subsection Participation Rate and CoV', 'Color', 'w');
    validRate = subParticipationRate > 0;
    logRate = nan(size(subParticipationRate));
    logRate(validRate) = log10(subParticipationRate(validRate));

    ax1 = subplot(1, 2, 1);
    [lo, hi] = safeRange(logRate(validRate), -4, 0);
    drawSubsections(ax1, PX, PY, logRate(:), jet(256), [lo hi]);
    cb1 = colorbar(ax1);  ylabel(cb1, 'Log_{10}(Rate [1/yr])');
    title(ax1, sprintf('(a) Subsection Participation Rates (Mw \\geq %.1f)', Mw_limit));
    xlabel(ax1, 'Longitude (°)');  ylabel(ax1, 'Latitude (°)');
    geoSetMapAxes(ax1, lat0);

    ax2 = subplot(1, 2, 2);
    covVals = nan(numSubsections, 1);
    if hasEnsembleCoV, covVals(validRate) = subCoV(validRate); end
    [lo, hi] = safeRange(covVals(~isnan(covVals)), 0, 1);
    drawSubsections(ax2, PX, PY, covVals, turbo(256), [lo hi]);
    cb2 = colorbar(ax2);  ylabel(cb2, 'CoV (\sigma / \mu)');
    if hasEnsembleCoV
        title(ax2, sprintf('(b) Participation-Rate CoV (Mw \\geq %.1f)', Mw_limit));
    else
        title(ax2, '(b) CoV (Ensemble Matrix Missing)');
    end
    xlabel(ax2, 'Longitude (°)');  ylabel(ax2, 'Latitude (°)');
    geoSetMapAxes(ax2, lat0);

    if hasEnsembleCoV
        activeCoV = subCoV(validRate & ~isnan(subCoV));
        if ~isempty(activeCoV)
            figure('Name', 'Subsection CoV Distribution', 'Color', 'w');
            histogram(activeCoV, 25, 'FaceColor', [0.2 0.5 0.7], 'EdgeColor', 'w', 'FaceAlpha', 0.8);
            grid on; box on; hold on;
            xline(median(activeCoV), 'r--', sprintf(' Median CoV: %.3f', median(activeCoV)), ...
                  'LineWidth', 2, 'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'right', ...
                  'FontSize', 10, 'FontWeight', 'bold');
            title('Distribution of Subsection Participation Rate CoV', 'FontSize', 11, 'FontWeight', 'bold');
            xlabel('Coefficient of Variation (CoV = \sigma / \mu)', 'FontSize', 10, 'FontWeight', 'bold');
            ylabel('Number of Subsections', 'FontSize', 10, 'FontWeight', 'bold');
            xlim([0, max(max(activeCoV) * 1.1, 0.6)]);
        end
    end

    % =====================================================================
    % MAP 7: SUBSECTION PROBABILITIES, POISSON vs BPT (log10, shared scale)
    % =====================================================================
    figure('Name', 'Subsection Probabilities (Poisson vs BPT) - Log10', 'Color', 'w');
    logP = nan(size(subPoissonProb));  v = subPoissonProb > 0 & ~isnan(subPoissonProb);  logP(v) = log10(subPoissonProb(v));
    logB = nan(size(subBPTProb));      v = subBPTProb > 0 & ~isnan(subBPTProb);          logB(v) = log10(subBPTProb(v));
    [lo, hi] = safeRange([logP(~isnan(logP)); logB(~isnan(logB))], -4, 0);

    ax1 = subplot(1, 2, 1);
    drawSubsections(ax1, PX, PY, logP(:), sharedCmap, [lo hi]);
    cb1 = colorbar(ax1);  ylabel(cb1, 'Log_{10}(Probability)');
    title(ax1, sprintf('(a) Log_{10} Poisson Prob. (%d-yr, Mw \\geq %.1f)', forecastWindow, Mw_limit));
    xlabel(ax1, 'Longitude (°)');  ylabel(ax1, 'Latitude (°)');
    geoSetMapAxes(ax1, lat0);

    ax2 = subplot(1, 2, 2);
    drawSubsections(ax2, PX, PY, logB(:), sharedCmap, [lo hi]);
    cb2 = colorbar(ax2);  ylabel(cb2, 'Log_{10}(Probability)');
    title(ax2, sprintf('(b) Log_{10} BPT Prob. (%d-yr, Mw \\geq %.1f)', forecastWindow, Mw_limit));
    xlabel(ax2, 'Longitude (°)');  ylabel(ax2, 'Latitude (°)');
    geoSetMapAxes(ax2, lat0);

    % =====================================================================
    % nested helper (needs the shared probability scale defined above)
    % =====================================================================
    function probMap(figName, probs, labelTxt, titleTxt)
        figure('Name', figName, 'Color', 'w');
        axp = axes;  hold(axp, 'on');
        for k = 1:numFaults
            fk = faultResults(k);  xk = UL(fk.coordsWGS(:,1));  yk = fk.coordsWGS(:,2);
            if faultParticipationRate(k) > 0
                zk = repmat(probs(k), size(xk));
                patch(axp, [xk; NaN], [yk; NaN], [zk; NaN], 'FaceColor', 'none', ...
                      'EdgeColor', 'flat', 'LineWidth', 3, 'CData', [zk; NaN]);
                text(axp, xk(1), yk(1), sprintf(' %s: %.1f%%', labelTxt, probs(k) * 100), ...
                     'FontSize', 7, 'Interpreter', 'tex');
            else
                plot(axp, xk, yk, ':', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.5);
            end
        end
        colormap(axp, sharedCmap);  clim(axp, [0 commonMaxProb]);
        cbp = colorbar(axp);  cbp.Ticks = probTicks;
        cbp.TickLabels = compose('%.2f', probTicks);  ylabel(cbp, 'Probability');
        title(axp, titleTxt);
        xlabel(axp, 'Longitude (°)');  ylabel(axp, 'Latitude (°)');
        geoSetMapAxes(axp, lat0);
    end
end

% =========================================================================
% LOCAL HELPERS
% =========================================================================
function drawSubsections(ax, PX, PY, vals, cmap, lims)
% Draws all subsection polygons at once (4 x N corner matrices), coloured by vals.
% NaN values are drawn in light grey.
    hold(ax, 'on');
    vals = vals(:);
    isn  = isnan(vals);
    % Faces/Vertices form: unambiguous for any number of polygons
    if any(isn)
        [V, F] = quadMesh(PX(:, isn), PY(:, isn));
        patch(ax, 'Faces', F, 'Vertices', V, 'FaceColor', [0.9 0.9 0.9], ...
              'EdgeColor', 'k', 'EdgeAlpha', 0.2, 'LineWidth', 0.3);
    end
    if any(~isn)
        [V, F] = quadMesh(PX(:, ~isn), PY(:, ~isn));
        patch(ax, 'Faces', F, 'Vertices', V, 'FaceVertexCData', vals(~isn), ...
              'FaceColor', 'flat', 'CDataMapping', 'scaled', ...
              'EdgeColor', 'k', 'EdgeAlpha', 0.3, 'LineWidth', 0.4);
    end
    colormap(ax, cmap);
    clim(ax, lims);
end

function [V, F] = quadMesh(X, Y)
% X, Y: 4 x n corner coordinates -> vertices [4n x 2] and faces [n x 4]
    n = size(X, 2);
    V = [X(:), Y(:)];
    F = reshape(1:4 * n, 4, n)';
end

function [lo, hi] = safeRange(v, defLo, defHi)
% Finite, non-degenerate colour limits (clim errors if lo >= hi).
    v = v(isfinite(v));
    if isempty(v), lo = defLo; hi = defHi; return; end
    lo = min(v);  hi = max(v);
    if lo == hi
        if lo > 0, lo = lo / 2; hi = hi * 2; else, hi = lo + 1; end
    end
end

function c = colorFromMap(val, lo, hi, cmap)
    t = min(max((val - lo) / (hi - lo), 0), 1);
    c = cmap(round(t * (size(cmap, 1) - 1)) + 1, :);
end
