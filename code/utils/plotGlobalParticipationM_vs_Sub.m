function plotGlobalParticipationM_vs_Sub(outputs, invData, bestRates, subsectionData, isTimeDependent, params, targets)
% PLOTGLOBALPARTICIPATIONM_VS_SUB - Generates UCERF3-style global system profiles
% supporting both Poisson (Stationary) and BPT (Time-Dependent) probability modulations.

    if nargin < 5 || isempty(isTimeDependent), isTimeDependent = false; end
    if isTimeDependent
        fprintf('📊 Generating Global Magnitude vs Subsection Participation Plots (BPT TIME-DEPENDENT)...\n');
        plotTitleStr = 'BPT Time-Dependent';
    else
        fprintf('📊 Generating Global Magnitude vs Subsection Participation Plots (POISSON STATIONARY)...\n');
        plotTitleStr = 'Poisson Stationary';
    end

    % --- Select exact rupture rates (TD from processAnnealingResults vs Stationary) ---
    if isTimeDependent
        assert(isstruct(outputs) && isfield(outputs, 'bestRates_BPT') && ~isempty(outputs.bestRates_BPT), ...
            'plotGlobalParticipationM_vs_Sub:MissingBestRatesBPT', ...
            'outputs.bestRates_BPT is required when isTimeDependent = true.');
        ratesVec = outputs.bestRates_BPT(:);
    else
        if isstruct(bestRates) && isfield(bestRates, 'mean') && ~isempty(bestRates.mean)
            ratesVec = bestRates.mean(:);
        else
            ratesVec = bestRates(:);
        end
    end

    numSubsections = height(subsectionData);
    numRuptures    = numel(ratesVec);
    activeRupIdx   = find(ratesVec > 0 & isfinite(ratesVec));

    hasPrecompSubs = isstruct(invData) && isfield(invData, 'rupSubs') && ~isempty(invData.rupSubs);
    if ~hasPrecompSubs
        logicalGsr = invData.Gsr > 0;
    end

    % --- Define Magnitude bins from target MFD range ---
    minmag     = min(targets.mfdBins) - 0.15;
    maxmag     = max(targets.mfdBins) + 0.15;
    magBins    = minmag:params.mag_delta:maxmag;
    numMagBins = numel(magBins);

    % --- Step 1: Populate Incremental Matrix (Magnitude x Subsections) ---
    incrementalMatrix = zeros(numMagBins, numSubsections);
    for idxLoop = 1:numel(activeRupIdx)
        r = activeRupIdx(idxLoop);
        rate = ratesVec(r);

        if hasPrecompSubs
            subsInvolved = invData.rupSubs{r};
        else
            subsInvolved = find(logicalGsr(r, :));
        end
        if isempty(subsInvolved), continue; end

        [~, magIdx] = min(abs(magBins - invData.Mw(r)));
        incrementalMatrix(magIdx, subsInvolved) = incrementalMatrix(magIdx, subsInvolved) + rate;
    end

    % --- Step 2: Cumulative Matrix (from high Mw down to low Mw) ---
    cumulativeMatrix = zeros(numMagBins, numSubsections);
    for m = 1:numMagBins
        cumulativeMatrix(m, :) = sum(incrementalMatrix(m:end, :), 1);
    end

    % --- Step 3: Log10 with floor at 10^-6 ---
    floorVal = -6;
    logIncremental = log10(max(incrementalMatrix, 10^floorVal));
    logIncremental(incrementalMatrix <= 0 | logIncremental < floorVal) = floorVal;

    logCumulative = log10(max(cumulativeMatrix, 10^floorVal));
    logCumulative(cumulativeMatrix <= 0 | logCumulative < floorVal) = floorVal;

    % --- Adaptive color limits above floor ---
    climVals = [logIncremental(logIncremental > floorVal); logCumulative(logCumulative > floorVal)];
    if isempty(climVals)
        cLimRange = [floorVal, -1];
    elseif exist('safeRange', 'file') == 2
        cLimRange = safeRange(climVals, [floorVal, -1]);
    else
        cLo = max(floorVal, floor(min(climVals) * 10) / 10);
        cHi = ceil(max(climVals) * 10) / 10;
        if cHi <= cLo, cHi = cLo + 1; end
        cLimRange = [cLo, cHi];
    end

    % =====================================================================
    % --- RENDER THE UCERF3 MASTER PLOT ---
    % =====================================================================
    figName = sprintf('Global System Participation Profiles (%s)', plotTitleStr);
    figure('Name', figName, 'Color', 'w');

    fids = subsectionData.Fault_ID(:);
    faultTransitions = find(diff(fids) ~= 0);
    if numel(unique(fids)) ~= (numel(faultTransitions) + 1)
        warning('plotGlobalParticipationM_vs_Sub:NonContiguousFaults', ...
            'Subsection Fault_IDs are not grouped contiguously; vertical fault dividers may split a fault.');
    end

    % --- TOP PANEL: Incremental Rate ---
    ax1 = subplot(2, 1, 1);
    imagesc(1:numSubsections, magBins, logIncremental);
    set(gca, 'YDir', 'normal');
    grid on;
    colormap(gca, jet);
    clim(cLimRange);
    title(sprintf('Incremental rate (%s)', plotTitleStr), 'FontWeight', 'bold', 'FontSize', 11, 'HorizontalAlignment', 'center');
    ylabel('Magnitude (M_w)');

    hold on;
    for t = 1:numel(faultTransitions)
        xline(faultTransitions(t) + 0.5, 'w-', 'LineWidth', 0.8);
    end

    % --- BOTTOM PANEL: Cumulative Rate ---
    ax2 = subplot(2, 1, 2);
    imagesc(1:numSubsections, magBins, logCumulative);
    set(gca, 'YDir', 'normal');
    grid on;
    colormap(gca, jet);
    clim(cLimRange);
    title(sprintf('Cumulative rate (%s)', plotTitleStr), 'FontWeight', 'bold', 'FontSize', 11, 'HorizontalAlignment', 'center');
    xlabel('Subsection ID'); ylabel('Magnitude (M_w)');

    hold on;
    for t = 1:numel(faultTransitions)
        xline(faultTransitions(t) + 0.5, 'w-', 'LineWidth', 0.8);
    end

    cb = colorbar(ax2, 'eastoutside');
    ylabel(cb, 'Log_{10} participation rate (events/yr)', 'FontSize', 10, 'FontWeight', 'bold');
    ax1.Position(3) = ax2.Position(3);

    fprintf('✅ %s Global profile plotted successfully.\n', plotTitleStr);
end
