function faultCoRuptureStats = analyzeFaultCoRupturePairs(faultResults, subsectionData, invData, bestRates, params)
% ANALYZECORUPTUREPAIRS - Analyzes and visualizes how frequently
% parent faults rupture together in multi-fault inversion solutions.

    numFaults = numel(faultResults);
    if numFaults == 0
        warning('analyzeFaultCoRupturePairs:EmptyFaults', 'No faultResults provided.');
        faultCoRuptureStats = struct('Table', table(), 'RatesMatrix', [], 'CountsMatrix', []);
        return;
    end

    if nargin >= 5 && isstruct(params) && isfield(params, 'rateThr') && ~isempty(params.rateThr)
        thr = params.rateThr;
    else
        thr = 0;
    end

    activeRupIdx = find(bestRates.mean > thr);

    % 1. Map Subsection Global ID -> Parent Fault ID
    subToFaultMap = zeros(height(subsectionData), 1);
    for nf = 1:numFaults
        subIdx = faultResults(nf).GlobalSubIndices;
        if ~isempty(subIdx)
            validSub = subIdx(subIdx >= 1 & subIdx <= height(subsectionData));
            subToFaultMap(validSub) = nf;
        end
    end

    % 2. Initialize symmetric co-rupture matrices
    coRuptureRates  = zeros(numFaults, numFaults);
    coRuptureCounts = zeros(numFaults, numFaults);

    fprintf('🧮 Analyzing multi-fault co-rupture statistics...\n');

    % 3. Loop over active ruptures and accumulate unique fault pairs once per event
    hasPrecompSubs = isstruct(invData) && isfield(invData, 'rupSubs') && ~isempty(invData.rupSubs);
    if ~hasPrecompSubs
        logicalGsr = invData.Gsr > 0;
    end

    for idxLoop = 1:numel(activeRupIdx)
        r = activeRupIdx(idxLoop);
        if hasPrecompSubs
            involvedSubs = invData.rupSubs{r};
        else
            involvedSubs = find(logicalGsr(r, :));
        end
        if isempty(involvedSubs), continue; end

        involvedFaults = unique(subToFaultMap(involvedSubs));
        involvedFaults(involvedFaults <= 0) = [];

        nInv = numel(involvedFaults);
        if nInv > 1
            rupRate = bestRates.mean(r);
            for i = 1:(nInv - 1)
                f1 = involvedFaults(i);
                for j = (i + 1):nInv
                    f2 = involvedFaults(j);
                    coRuptureRates(f1, f2)  = coRuptureRates(f1, f2) + rupRate;
                    coRuptureRates(f2, f1)  = coRuptureRates(f2, f1) + rupRate;
                    coRuptureCounts(f1, f2) = coRuptureCounts(f1, f2) + 1;
                    coRuptureCounts(f2, f1) = coRuptureCounts(f2, f1) + 1;
                end
            end
        end
    end

    % Extract upper triangle for ranking
    pairList = [];
    if isfield(faultResults, 'Name')
        faultNames = {faultResults.Name};
    else
        faultNames = arrayfun(@(k) sprintf('Fault %d', k), 1:numFaults, 'UniformOutput', false);
    end

    for i = 1:(numFaults - 1)
        for j = (i + 1):numFaults
            if coRuptureCounts(i, j) > 0
                pairList = [pairList; struct( ...
                    'Fault1', faultNames{i}, ...
                    'Fault2', faultNames{j}, ...
                    'RuptureCount', coRuptureCounts(i, j), ...
                    'CombinedRate', coRuptureRates(i, j), ...
                    'MeanReturnPeriod', 1 / coRuptureRates(i, j))]; %#ok<AGROW>
            end
        end
    end

    % 4. Sort and Print Top Co-Rupturing Pairs by Rate
    if ~isempty(pairList)
        T = struct2table(pairList);
        T = sortrows(T, 'CombinedRate', 'descend');

        fprintf('\n🏆 TOP MULTI-FAULT CO-RUPTURE PAIRS (Ranked by Rate):\n');
        disp(T(1:min(15, height(T)), :));
        faultCoRuptureStats.Table = T;
    else
        fprintf('ℹ️ No multi-fault co-ruptures found active in the current inversion solution.\n');
        faultCoRuptureStats.Table = table();
    end

    % 5. PLOT CO-RUPTURE MATRICES (masking zero/inactive pairs to grey)
    figure('Name', 'Fault Section Co-Rupture Matrix', 'Color', 'w');

    % Subplot 1: Shared Rates (Log10)
    ax1 = subplot(1, 2, 1);
    logRatesPlot = log10(coRuptureRates);
    validRates = (coRuptureRates > 0) & isfinite(logRatesPlot);
    logRatesPlot(~validRates) = NaN;

    imagesc(ax1, logRatesPlot, 'AlphaData', double(validRates));
    set(ax1, 'Color', [0.92 0.92 0.92], ...
             'XTick', 1:numFaults, 'XTickLabel', faultNames, 'XTickLabelRotation', 45, ...
             'YTick', 1:numFaults, 'YTickLabel', faultNames, 'FontSize', 8, 'TickLabelInterpreter', 'none');
    colormap(ax1, jet);
    cb1 = colorbar(ax1);
    ylabel(cb1, 'Co-Rupture Rate [Log_{10}(events/yr)]');
    title(ax1, 'Shared Annual Event Rates');
    axis(ax1, 'square'); grid(ax1, 'on');

    % Subplot 2: Actual Rupture Counts
    ax2 = subplot(1, 2, 2);
    countsPlot = double(coRuptureCounts);
    validCounts = coRuptureCounts > 0;
    countsPlot(~validCounts) = NaN;

    imagesc(ax2, countsPlot, 'AlphaData', double(validCounts));
    set(ax2, 'Color', [0.92 0.92 0.92], ...
             'XTick', 1:numFaults, 'XTickLabel', faultNames, 'XTickLabelRotation', 45, ...
             'YTick', 1:numFaults, 'YTickLabel', faultNames, 'FontSize', 8, 'TickLabelInterpreter', 'none');
    colormap(ax2, flipud(hot));
    cb2 = colorbar(ax2);
    ylabel(cb2, 'Number of Active Unique Ruptures');
    title(ax2, 'Shared Unique Active Ruptures (Count)');
    axis(ax2, 'square'); grid(ax2, 'on');

    % Save data matrices into output struct
    faultCoRuptureStats.RatesMatrix  = coRuptureRates;
    faultCoRuptureStats.CountsMatrix = coRuptureCounts;
end
