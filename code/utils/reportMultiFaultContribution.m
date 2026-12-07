function reportMultiFaultContribution(faultResults, subsectionData, invData, bestRates, params)
% REPORTMULTIFAULTCONTRIBUTION - Calculates the absolute and percentage 
% contribution of single-fault vs multi-fault ruptures in terms of both 
% event rates (frequency) and seismic moment rates, and plots a stacked MFD chart.

    if nargin >= 5 && isstruct(params) && isfield(params, 'rateThr') && ~isempty(params.rateThr)
        thr = params.rateThr;
    else
        thr = 0;
    end

    if isstruct(bestRates) && isfield(bestRates, 'mean')
        ratesVec = bestRates.mean(:);
    else
        ratesVec = bestRates(:);
    end

    activeRupIdx = find(ratesVec > thr);
    numFaults = numel(faultResults);

    % Map Global Subsection ID -> Parent Fault ID
    subToFaultMap = zeros(height(subsectionData), 1);
    for nf = 1:numFaults
        subIdx = faultResults(nf).GlobalSubIndices;
        if ~isempty(subIdx)
            validSub = subIdx(subIdx >= 1 & subIdx <= height(subsectionData));
            subToFaultMap(validSub) = nf;
        end
    end

    % Initialize counters for Rates and Moment Rates
    totalRateSingle   = 0;
    totalRateMulti    = 0;
    totalMoRateSingle = 0;
    totalMoRateMulti  = 0;

    numActive    = numel(activeRupIdx);
    isMultiFault = false(numActive, 1);
    rupMw        = invData.Mw(activeRupIdx);

    if numActive == 0
        fprintf('ℹ️ No active ruptures above threshold (rate > %.3e).\n', thr);
        return;
    end

    hasPrecompSubs = isstruct(invData) && isfield(invData, 'rupSubs') && ~isempty(invData.rupSubs);
    if ~hasPrecompSubs
        logicalGsr = invData.Gsr > 0;
    end

    for k = 1:numActive
        r = activeRupIdx(k);

        if hasPrecompSubs
            involvedSubs = invData.rupSubs{r};
        else
            involvedSubs = find(logicalGsr(r, :));
        end

        involvedFaults = unique(subToFaultMap(involvedSubs));
        involvedFaults(involvedFaults <= 0) = [];

        rupRate   = ratesVec(r);
        rupMoRate = rupRate * invData.Mo(r);

        if numel(involvedFaults) > 1
            isMultiFault(k) = true;
            totalRateMulti   = totalRateMulti + rupRate;
            totalMoRateMulti = totalMoRateMulti + rupMoRate;
        else
            totalRateSingle   = totalRateSingle + rupRate;
            totalMoRateSingle = totalMoRateSingle + rupMoRate;
        end
    end

    grandTotalRate   = totalRateSingle + totalRateMulti;
    grandTotalMoRate = totalMoRateSingle + totalMoRateMulti;

    if grandTotalRate > 0
        pctRateSingle = (totalRateSingle / grandTotalRate) * 100;
        pctRateMulti  = (totalRateMulti / grandTotalRate) * 100;
    else
        pctRateSingle = 0;
        pctRateMulti  = 0;
    end

    if grandTotalMoRate > 0
        pctMoRateSingle = (totalMoRateSingle / grandTotalMoRate) * 100;
        pctMoRateMulti  = (totalMoRateMulti / grandTotalMoRate) * 100;
    else
        pctMoRateSingle = 0;
        pctMoRateMulti  = 0;
    end

    % Print clean report to command window
    fprintf('\n=========================================================\n');
    fprintf('📊 SEISMIC BUDGETING: SINGLE VS MULTI-FAULT EVENTS\n');
    fprintf('=========================================================\n');
    fprintf('Total Active Ruptures in Solution: %d\n\n', numActive);

    fprintf('📈 BY EVENT FREQUENCY RATE (events/yr):\n');
    fprintf('  ▪️ Single-Fault Ruptures:  %.5f/yr  (%.1f%%)\n', totalRateSingle, pctRateSingle);
    fprintf('  ▪️ Multi-Fault Ruptures:   %.5f/yr  (%.1f%%)\n', totalRateMulti, pctRateMulti);
    fprintf('  Total System Event Rate:   %.5f/yr\n\n', grandTotalRate);

    fprintf('⚡ BY SEISMIC MOMENT RATE RELEASE (N·m/yr):\n');
    fprintf('  ▪️ Single-Fault Ruptures:  %.2e N·m/yr (%.1f%%)\n', totalMoRateSingle, pctMoRateSingle);
    fprintf('  ▪️ Multi-Fault Ruptures:   %.2e N·m/yr (%.1f%%)\n', totalMoRateMulti, pctMoRateMulti);
    fprintf('  Total System Moment Rate:  %.2e N·m/yr\n', grandTotalMoRate);
    fprintf('=========================================================\n\n');

    % =====================================================================
    % PLOT: STACKED HISTOGRAM OF RUPTURE COUNTS BY MAGNITUDE (Mw)
    % =====================================================================
    mwBinWidth = 0.1;
    minMw = floor(min(rupMw) / mwBinWidth) * mwBinWidth;
    maxMw = ceil(max(rupMw) / mwBinWidth) * mwBinWidth;
    if minMw == maxMw
        maxMw = minMw + mwBinWidth;
    end
    mwEdges = minMw:mwBinWidth:maxMw;

    singleCounts = histcounts(rupMw(~isMultiFault), mwEdges);
    multiCounts  = histcounts(rupMw(isMultiFault), mwEdges);

    mwCenters = mwEdges(1:end-1) + mwBinWidth / 2;

    figure('Name', 'Rupture Distribution by Magnitude', 'Color', 'w');

    hBar = bar(mwCenters, [singleCounts', multiCounts'], 1.0, 'stacked');
    hBar(1).FaceColor = [0.2 0.4 0.8];
    hBar(2).FaceColor = [0.85 0.25 0.2];

    grid on;
    xlabel('Magnitude (M_w)', 'Interpreter', 'tex');
    ylabel('Number of Ruptures');
    title('Single-Fault vs Multi-Fault ruptures by magnitude bin');
    legend({'Single-Fault Ruptures', 'Multi-Fault Ruptures'}, 'Location', 'northeast');

    ylimits = ylim;
    ylim([0 ylimits(2) * 1.05]);
end
