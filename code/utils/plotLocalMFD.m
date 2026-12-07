function plotLocalMFD(bestRates, invData, targets, GSD, params)
% PLOTLOCALMFD - Saves one MFD plot per fault in './Output/FaultMFD/': area-apportioned model
% cumulative MFD against a Truncated G-R target calibrated on the fault's seismic moment rate.
%
% Conventions aligned with the inversion:
%   * fault order = Fault_ID order (invData.faultRuptureIndices / invData.faultNames),
%     NOT alphabetical;
%   * targets.minSR/maxSR are ALREADY seismic (coupling-scaled): not multiplied by coupling again;
%   * aseismicity read directly from GSD.Aseismicity;
%   * model rupture rates are weighted by the fraction of rupture area on the fault
%     (A_on_f / A_rup) so the cumulative model MFD is commensurable with faultMoRate;
%   * target b-value of the fault from targets.faultB (NaN = no constraint -> regional params.b_val);
%   * model b-value with the same Aki estimator and bin correction as the energy function.

    fprintf('Generating and saving individual Fault MFD plots (Truncated GR target)...\n');

    assert(isfield(invData, 'faultRuptureIndices') && isfield(invData, 'faultNames') && isfield(invData, 'faultMmin'), ...
        'invData lacks the per-fault lists: run addInversionAuxData at the end of prepareInversionData.');
    assert(ismember('Aseismicity', GSD.Properties.VariableNames), 'GSD lacks the Aseismicity column.');
    assert(isstruct(invData) && isfield(invData, 'Gsr') && ~isempty(invData.Gsr), ...
        'invData lacks Gsr matrix.');

    outputDir = './Output/FaultMFD';
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
        fprintf('Created directory: %s\n', outputDir);
    end

    mu  = params.mu;
    red = params.MoRateReduction;
    dM  = params.mag_delta;

    if nargin >= 5 && isstruct(params) && isfield(params, 'rateThr') && ~isempty(params.rateThr)
        rateThr = params.rateThr;
    else
        rateThr = 0;
    end

    if isstruct(bestRates)
        if isfield(bestRates, 'mean') && ~isempty(bestRates.mean)
            rates = bestRates.mean(:);
        elseif isfield(bestRates, 'bestOfBest') && ~isempty(bestRates.bestOfBest)
            rates = bestRates.bestOfBest(:);
        else
            error('plotLocalMFD:MissingRates', 'bestRates struct lacks .mean or .bestOfBest.');
        end
    else
        rates = bestRates(:);
    end

    bins       = targets.mfdBins(:);
    numBins    = numel(bins);
    M_bins     = 10.^(1.5 .* bins + 9.05); % Hanks & Kanamori
    faultNames = invData.faultNames;
    nF         = numel(faultNames);
    hasFaultB  = isfield(targets, 'faultB');

    % Precompute subsection areas and total area for each rupture
    if ismember('Area_km2', GSD.Properties.VariableNames)
        subArea_km2 = GSD.Area_km2(:);
    else
        subArea_km2 = GSD.Length_km(:) .* GSD.Width_km(:);
    end
    logicalGsr       = invData.Gsr > 0;
    rupTotalArea_km2 = sum(logicalGsr .* subArea_km2', 2);

    for f = 1:nF
        faultName = faultNames{f};
        idx       = invData.faultRuptureIndices{f};
        idx       = idx(:);
        rows      = (GSD.Fault_ID == f);

        % ---- 1. Geological seismic moment rate of the fault ----
        faultMoRate = 0;
        if any(rows)
            L_m       = GSD.Length_km(rows) * 1000;
            W_m       = GSD.Width_km(rows)  * 1000;
            srSeismic = (targets.minSR(rows) + targets.maxSR(rows)) / 2; % already coupling-scaled
            faultMoRate = sum(mu .* L_m .* W_m .* (1 - GSD.Aseismicity(rows)) .* srSeismic) * (1 - red);
        end

        % ---- 2. Area-apportioned model MFD of the fault ----
        inc    = zeros(numBins, 1);
        fm     = [];
        fr     = [];
        minMag = Inf;
        maxMag = -Inf;

        if ~isempty(idx) && any(rows)
            fm     = invData.Mw(idx);
            fm     = fm(:);
            fr_raw = rates(idx);
            fr_raw = fr_raw(:);

            minMag = min(fm);
            maxMag = max(fm);

            % Fraction of each rupture's area lying on fault f
            areaOnFault_rup = sum(logicalGsr(idx, rows) .* subArea_km2(rows)', 2);
            rupArea_idx     = rupTotalArea_km2(idx);
            fracOnFault     = zeros(numel(idx), 1);
            validArea       = rupArea_idx > 0;
            fracOnFault(validArea) = areaOnFault_rup(validArea) ./ rupArea_idx(validArea);

            fr = fr_raw .* fracOnFault;

            binIdx_f  = targets.rupBinIdx(idx);
            binIdx_f  = binIdx_f(:);
            validBins = isfinite(binIdx_f) & (binIdx_f >= 1) & (binIdx_f <= numBins);
            if any(validBins)
                inc = accumarray(binIdx_f(validBins), fr(validBins), [numBins 1]);
            end
        end

        cum = flipud(cumsum(flipud(inc)));

        % ---- 3. Target and model b-value ----
        targetB = NaN;
        if hasFaultB && f <= numel(targets.faultB)
            targetB = targets.faultB(f);
        end
        constrained = ~isnan(targetB);
        if ~constrained
            targetB = params.b_val;
        end

        currentB = NaN;
        if ~isempty(fr) && nnz(fr > rateThr) > 2 && sum(fr) > 0
            denom = max(sum(fr .* fm) / sum(fr) - (invData.faultMmin(f) - dM / 2), 1e-6);
            currentB = min(max(log10(exp(1)) / denom, 0.1), 2.0);
        end

        % ---- 4. Truncated G-R target ----
        targetCum = zeros(numBins, 1);
        if faultMoRate > 0 && isfinite(minMag) && isfinite(maxMag)
            Mt   = 10^(1.5 * minMag + 9.05);
            Mxp  = 10^(1.5 * (maxMag + dM) + 9.05);
            Beta = (2/3) * targetB;

            denomGR = 1 - (Mt / Mxp)^Beta;
            if isfinite(denomGR) && abs(denomGR) > eps
                TruncGR = (((Mt ./ M_bins).^Beta) - ((Mt ./ Mxp).^Beta)) ./ denomGR;
                TruncGR(bins < minMag) = NaN;
                TruncGR(bins > maxMag) = 0;
                TruncGR(isnan(TruncGR)) = 0;

                Inc_GR = -diff([TruncGR; 0]);
                Inc_Mo = Inc_GR .* M_bins;
                if sum(Inc_Mo) > 0
                    scale     = faultMoRate / sum(Inc_Mo); % rates so sum(rate * Mo) = faultMoRate
                    targetInc = Inc_GR * scale;
                    targetInc(~isfinite(targetInc)) = 0;
                    targetCum = flipud(cumsum(flipud(targetInc)));
                    targetCum(bins < minMag | bins > maxMag) = NaN;
                end
            end
        end

        % ---- 5. Figure ----
        hFig = figure('Name', faultName, 'Color', 'w', 'Position', [100 100 700 550], 'Visible', 'off');
        ax   = axes(hFig);
        hold(ax, 'on');

        h_targ = [];
        if any(targetCum > 0, 'all')
            h_targ = plot(ax, bins, targetCum, 'r--', 'LineWidth', 1.8, ...
                          'DisplayName', sprintf('Truncated GR Target (b = %.2f)', targetB));
        end
        h_mod = plot(ax, bins, cum, 'b-o', 'LineWidth', 2.0, 'MarkerSize', 5, ...
                     'MarkerFaceColor', 'b', 'DisplayName', 'Model MFD (Area-Apportioned)');

        set(ax, 'YScale', 'log', 'FontSize', 11);
        grid(ax, 'on');
        box(ax, 'on');

        vals = [cum(cum > 0); targetCum(targetCum > 0)];
        if isempty(vals)
            vals = 1e-3;
        end
        hi = max(vals) * 5;
        lo = max(10^floor(log10(min(vals))), hi * 1e-9);
        if lo >= hi
            lo = hi / 100;
        end
        ylim(ax, [lo, hi]);
        xlim(ax, [min(bins) - 0.1, max(bins) + 0.2]);

        ylabel(ax, 'Cumulative Rate (N \geq Mw)', 'FontSize', 12);
        xlabel(ax, 'Magnitude (Mw)', 'FontSize', 12);

        if constrained
            note = 'fault constraint';
        else
            note = 'regional b-value';
        end
        if ~isnan(currentB)
            line2 = sprintf('b_{target} = %.2f (%s), b_{model} = %.2f', targetB, note, currentB);
        else
            line2 = sprintf('b_{target} = %.2f (%s), b_{model} = NaN', targetB, note);
        end
        title(ax, {strrep(sprintf('Fault MFD: %s', faultName), '_', '\_'), line2}, ...
              'Interpreter', 'tex', 'FontSize', 13, 'FontWeight', 'bold');

        if ~isempty(h_targ)
            legend(ax, [h_mod, h_targ], 'Location', 'southwest', 'FontSize', 11);
        else
            legend(ax, h_mod, 'Location', 'southwest', 'FontSize', 11);
        end

        % ---- 6. Export ----
        safeName = regexprep(faultName, '[ \/\\:\*\?"<>\|]', '_');
        saveas(hFig, fullfile(outputDir, sprintf('MFD_%s.png', safeName)));
        close(hFig);
    end

    fprintf('All individual fault MFD plots saved into "%s".\n', outputDir);
end
