function [bestRates, energyHistory] = runSimulatedAnnealing(invData, targets, params, faultResults)
% RUNSIMULATEDANNEALING - Parallel Ensemble with Fast O(1) Delta-Energy Updating
% Minimizes total energy using sufficient statistics and incremental updates.
    
    % --- 1. HYPERPARAMETERS & SEED SETUP ---
    numIter = params.numIter;
    numRuns = params.runSA;
    T_init  = 10.0;
    T_final = 0.001;
    cooling_rate = (T_final / T_init)^(1 / numIter); 
    
    numRup = invData.numRuptures;
    numFaults = length(faultResults);
    
    % --- SEISMOTECTONIC STATIC DELTASCALE CALIBRATION ---
    validSR = targets.maxSR(targets.maxSR > 0);
    if ~isempty(validSR)
        referenceSR = prctile(validSR, 10); 
        staticDeltaScale = referenceSR; 
    else
        staticDeltaScale = 1e-4; 
    end
    
    % Filtering valid ruptures (exclude segmentation/bad violations)
    validRupIdx = find(~invData.isBad);
    numValid = numel(validRupIdx);
    
    % =========================================================================
    % ⚠️ INTELLIGENT WARNING: INITIAL ITERATION SUFFICIENCY CHECK
    % =========================================================================
    samplingFactorK = numIter / numValid;
    minRecommendedK = params.minRecommendedK;
    
    if samplingFactorK < minRecommendedK
        warning('⚠️ INSUFFICIENT ITERATIONS DETECTED relative to the scale of the problem!');
        fprintf('   ---------------------------------------------------------------------------\n');
        fprintf('   👉 You have set %d iterations for %d valid ruptures.\n', numIter, numValid);
        fprintf('   👉 Each rupture will be sampled an average of %.1f times.\n', samplingFactorK);
        fprintf('   🔔 SUGGESTION: Increase the number of iterations to at least %d for this configuration,\n', numValid * 2000);
        fprintf('      or proceed knowing that the results might be underfitted.\n');
        fprintf('   ---------------------------------------------------------------------------\n\n');
        pause(3); 
    end
    
    % History thinning configuration (saves memory)
    histStep = max(1, floor(numIter / 5000));
    nHist    = floor(numIter / histStep);
    
    % Pre-allocate ensemble variables for parfor
    ensembleRates = zeros(numRup, numRuns);
    bestEnergies  = zeros(1, numRuns);
    energyHistory = zeros(nHist, numRuns); 
    acceptRate    = zeros(1, numRuns);
    
    % Use parallel pool constants to broadcast large static matrices efficiently
    invC = parallel.pool.Constant(invData);
    tgtC = parallel.pool.Constant(targets);
    
    fprintf('\n🚀 Starting Parallel SA Ensemble (%d Runs)...\n', numRuns);
    totalAnnealingTimer = tic; 
    
   % --- 2. PARALLEL ENSEMBLE LOOP ---
    parfor n = 1:numRuns
        invD = invC.Value;  
        tgt  = tgtC.Value;
        
        if isfield(params, 'seed')
            rng(params.seed + n);
        end
        
        localRates = zeros(numRup, 1);
        state = initEnergyState(localRates, invD, tgt);
        
        bestRatesInRun  = localRates;
        bestEnergyInRun = state.totalEnergy;
        T = T_init;  
        nAcc = 0;
        hist = zeros(nHist, 1);
        runTimer = tic;
        
        for i = 1:numIter
            idx     = validRupIdx(randi(numValid));
            oldRate = localRates(idx);
            
            D_char = 0.5 + 1.5 * rand();

            % Rate perturbation scale = (referenceSR / D_char)
            currentDeltaScale = (staticDeltaScale / D_char);

            % Proposed delta step with exact zero truncation (no negative rates)
            delta = (rand() - 0.5) * currentDeltaScale;
            if oldRate + delta < 0
                delta = -oldRate; 
            end
            newRate = oldRate + delta;
            
            % O(1) Delta Energy Evaluation
            [dE, upd] = updateEnergyDelta(idx, delta, oldRate, state, invD, tgt);
            
            if dE < 0 || rand() < exp(-dE / T)
                localRates(idx) = newRate;
                
                % Fast state update using the 'upd' structure (no full copies)
                state.currentSR(upd.subs)     = upd.newSR;
                state.currentMFD(upd.bin)     = upd.newM;
                if ~isempty(upd.pS), state.currentPaleo(upd.pS) = upd.newP; end
                if tgt.useLocalMFD
                    state.S0(upd.F)   = upd.S0;   
                    state.S1(upd.F)   = upd.S1;
                    state.nAct(upd.F) = upd.nA; 
                    state.eB(upd.F)   = upd.eB;
                end
                state.totalEnergy = state.totalEnergy + dE;
                nAcc = nAcc + 1;
                
                % Save best state only during the cold phase to reduce overhead
                if T < 0.1 * T_init && state.totalEnergy < bestEnergyInRun
                    bestEnergyInRun = state.totalEnergy;
                    bestRatesInRun  = localRates;
                end
            end
            
            T = T * cooling_rate;
            
            % Store history at thinned intervals
            if mod(i, histStep) == 0 && (i / histStep) <= nHist
                hist(i / histStep) = state.totalEnergy;
            end
        end
        
        energyHistory(:, n) = hist;
        acceptRate(n) = nAcc / numIter;
        
        % Fallback if final cooling phase wasn't reached deep enough
        if all(bestRatesInRun == 0)
         bestRatesInRun  = localRates;
         bestEnergyInRun = state.totalEnergy;
        end
        
        runTime = toc(runTimer);
        ensembleRates(:, n) = bestRatesInRun;
        
        % Drift check against exact recalculation
        checkState = initEnergyState(bestRatesInRun, invD, tgt);
        if abs(checkState.totalEnergy - bestEnergyInRun) > max(params.rateThr * abs(checkState.totalEnergy), 1e-10)
            warning('Run %d: energy drift detected (tracked %.3e vs true %.3e).', n, bestEnergyInRun, checkState.totalEnergy);
        end
        bestEnergies(n) = checkState.totalEnergy;
        
        fprintf('✅ Worker Run %d finished in %.1fs (⚡ %.0f it/s, Accept: %.1f%%). Energy: %.2e\n', ...
                n, runTime, numIter/runTime, 100*acceptRate(n), checkState.totalEnergy);
    end
    
    % --- GLOBAL REPORT ---
    totalTime = toc(totalAnnealingTimer);
    totalIterationsAllRuns = numIter * numRuns;
    globalItsPerSec = totalIterationsAllRuns / totalTime;
    
    fprintf('\n=========================================================\n');
    fprintf('⚡ PERFORMANCE SUMMARY (Simulated Annealing Engine):\n');
    fprintf('   Total Runs Executed:       %d\n', numRuns);
    fprintf('   Total Iterations Processed: %d (%d per run)\n', totalIterationsAllRuns, numIter);
    fprintf('   Total Execution Time:      %.2f seconds\n', totalTime);
    fprintf('   🚀 Aggregated Throughput:   %.0f iter/sec (across all parallel workers)\n', globalItsPerSec);
    fprintf('=========================================================\n\n');
    
    % --- 3. EPISTEMIC ENSEMBLE ANALYSIS ---
    [~, absoluteBestRunIdx] = min(bestEnergies);
    bestRates = struct();
    bestRates.matrix     = ensembleRates;
    bestRates.mean       = mean(ensembleRates, 2);
    bestRates.p5         = prctile(ensembleRates, 5, 2);
    bestRates.p16        = prctile(ensembleRates, 16, 2);
    bestRates.p50        = prctile(ensembleRates, 50, 2);
    bestRates.p84        = prctile(ensembleRates, 84, 2);
    bestRates.p95        = prctile(ensembleRates, 95, 2);
    bestRates.bestOfBest = ensembleRates(:, absoluteBestRunIdx);
    bestRates.bestEnergies = bestEnergies(:);
    if isfield(params, 'seed')
        bestRates.runSeeds = params.seed + (1:numRuns)';
        bestRates.bestOfBestSeed = params.seed + absoluteBestRunIdx;
    end
    
    fprintf('🏆 Global Minimum Solution Found in Run #%d.\n', absoluteBestRunIdx);
    
    % --- 4. DIAGNOSTIC PLOTS & STABILITY ANALYSIS ---
    mean_rup_all = mean(ensembleRates, 2);
    std_rup_all  = std(ensembleRates, 0, 2);
    active_rup   = mean_rup_all > params.rateThr; 
    cv_rup_vec   = std_rup_all(active_rup) ./ mean_rup_all(active_rup); 
    
    all_runs_SR  = invData.Gsr' * (ensembleRates .* invData.Dr);
    mean_fault   = mean(all_runs_SR, 2);
    std_fault    = std(all_runs_SR, 0, 2);
    active_fault = mean_fault > params.rateThr;
    cv_fault_vec = std_fault(active_fault) ./ mean_fault(active_fault); 
    
    % Figure 1: Ensemble CV Histograms
    figure('Name', 'Ensemble CV Histograms', 'Color', 'w');
    subplot(1, 2, 1);
    histogram(cv_rup_vec, 30, 'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'w');
    grid on; box on;
    title('a) Rupture-Level Rate Variability', 'FontSize', 11, 'FontWeight', 'bold');
    xlabel('Coefficient of Variation (CV)', 'FontSize', 10, 'FontWeight', 'bold');
    ylabel('Number of Ruptures', 'FontSize', 10, 'FontWeight', 'bold');
    if ~isempty(cv_rup_vec)
        xline(median(cv_rup_vec), 'r--', sprintf(' Median: %.2f', median(cv_rup_vec)), ...
              'LineWidth', 1.5, 'LabelVerticalAlignment', 'top', ...
              'LabelHorizontalAlignment', 'left', 'FontSize', 10);
    end
    
    subplot(1, 2, 2);
    histogram(cv_fault_vec, 15, 'FaceColor', [0.8 0.4 0.2], 'EdgeColor', 'w');
    grid on; box on;
    title('b) Subsection-Level Slip Rate Variability', 'FontSize', 11, 'FontWeight', 'bold');
    xlabel('Coefficient of Variation (CV)', 'FontSize', 10, 'FontWeight', 'bold');
    ylabel('Number of Subsections', 'FontSize', 10, 'FontWeight', 'bold');
    if ~isempty(cv_fault_vec)
        xline(median(cv_fault_vec), 'r--', sprintf(' Median: %.2f', median(cv_fault_vec)), ...
              'LineWidth', 1.5, 'LabelVerticalAlignment', 'top', ...
              'LabelHorizontalAlignment', 'left', 'FontSize', 10);
    end
    sgtitle('Ensemble Solution Variability Across Independent Runs', 'FontSize', 12, 'FontWeight', 'bold');
    
    % Figure 2: Slip Rate Match with Bounds
    meanSR = mean(all_runs_SR, 2);
    p5_SR  = prctile(all_runs_SR, 5, 2);
    p95_SR = prctile(all_runs_SR, 95, 2);
    numSub = length(meanSR);
    x_idx  = 1:numSub;
    
    figure('Name', 'Slip Rate Match', 'Color', 'w');
    fill([x_idx, fliplr(x_idx)], [p95_SR', fliplr(p5_SR')], ...
         [0.85 0.85 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.6, ...
         'DisplayName', 'Ensemble 95% Bounds (p5-p95)'); 
    hold on;
    plot(targets.maxSR, '--', 'Color', [0 0.447 0.741], 'LineWidth', 1.2, 'DisplayName', 'Max Target');
    plot(targets.minSR, '--', 'Color', [0.85 0.325 0.098], 'LineWidth', 1.2, 'DisplayName', 'Min Target');
    meanTarget = (targets.maxSR + targets.minSR) / 2;
    plot(meanTarget, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Mean Target');
    plot(meanSR, 'r', 'LineWidth', 1.5, 'DisplayName', 'Model (Ensemble Mean)');
    grid on; box on;
    title('Slip Rate Inversion Results & Ensemble Stability', 'FontSize', 12);
    ylabel('Slip Rate (m/yr)', 'FontSize', 11, 'FontWeight', 'bold');
    xlabel('Subsection Index', 'FontSize', 11, 'FontWeight', 'bold');
    xlim([1, numSub]);
    legend('Location', 'northeastoutside');
    
    % Figure 3: Normalized Slip Rate Position Index (R_i Test)
    SR_min = targets.minSR(:);
    SR_max = targets.maxSR(:);
    range_SR = SR_max - SR_min;
    range_SR(range_SR == 0) = eps; 
    R_all = (all_runs_SR - SR_min) ./ range_SR;
    R_mean = mean(R_all, 2);
    
    figure('Name', 'Normalized Slip Rate Position (Ri Analysis)', 'Color', 'w');
    plot(1:length(R_mean), R_mean, 'o-', 'Color', [0.1 0.4 0.6], 'LineWidth', 1.2, ...
         'MarkerFaceColor', [0.2 0.6 0.8], 'MarkerSize', 5, 'DisplayName', '\overline{R_i} per Subsection');
    hold on;
    yline(0, 'k:', 'Min Bound (0)');
    yline(1, 'k:', 'Max Bound (1)');
    grid on; box on;
    title('Mean Relative Position of R_i per Subsection', 'FontSize', 11, 'FontWeight', 'bold');
    xlabel('Subsection Index', 'FontSize', 10, 'FontWeight', 'bold');
    ylabel('R_i', 'FontSize', 10, 'FontWeight', 'bold');
    ylim([-0.1 1.1]);
    xlim([1 length(R_mean)]);

    % Figure 4: SA Convergence History
    figure('Name', 'Convergence History', 'Color', 'w');
    x_iterations = (1:nHist) * histStep;
    semilogy(x_iterations, energyHistory, 'LineWidth', 1.2);
    grid on; box on;
    xlabel('Iteration', 'FontSize', 11, 'FontWeight', 'bold'); 
    ylabel('Total Energy (Log Scale)', 'FontSize', 11, 'FontWeight', 'bold');
    title('SA Convergence History (Ensemble Runs)', 'FontSize', 12, 'FontWeight', 'bold');
    xlim([1, numIter]);

   % Figure 5: Paleoseismic Match Across All Subsections with Ensemble Bounds
    if isfield(targets, 'paleoRate') && ~isempty(targets.paleoRate) && ...
            isfield(invData, 'Gpaleo') && ~isempty(invData.Gpaleo) && ...
            isfield(invData, 'Gsr') && ~isempty(invData.Gsr)
        paleoTarget = targets.paleoRate(:);
        pIdx = find(isfinite(paleoTarget) & paleoTarget > 0);

        if ~isempty(pIdx)
            numSub = size(invData.Gsr, 2);
            x_sub  = 1:numSub;

            % Base rate across all subsections from Gsr participation: [numSub x numRuns]
            all_runs_subRate = double(invData.Gsr > 0)' * ensembleRates;

            % Observable paleoseismic rates at paleo sites from Gpaleo: [numPaleoSites x numRuns]
            all_runs_paleo = invData.Gpaleo(:, pIdx)' * ensembleRates;

            % Map each paleo site to its primary subsection index in 1:numSub
            subOfSite = nan(numel(pIdx), 1);
            for k = 1:numel(pIdx)
                rupCand = find(invData.Gpaleo(:, pIdx(k)) > 0);
                if ~isempty(rupCand)
                    subScores = sum(double(invData.Gsr(rupCand, :) > 0), 1);
                    [maxScore, bestSub] = max(subScores);
                    if maxScore > 0
                        subOfSite(k) = bestSub;
                    end
                end
            end

            % Replace subsection series with Gpaleo observable rates where paleo sites exist
            for s = 1:numSub
                matchedSites = find(subOfSite == s);
                if ~isempty(matchedSites)
                    all_runs_subRate(s, :) = mean(all_runs_paleo(matchedSites, :), 1);
                end
            end

            meanSub = mean(all_runs_subRate, 2);
            p5_sub  = prctile(all_runs_subRate, 5, 2);
            p95_sub = prctile(all_runs_subRate, 95, 2);

            figure('Name', 'Paleoseismic Match', 'Color', 'w');
            hold on;

            % Ensemble 95% bounds (p5-p95) across all subsections
            validBand = isfinite(meanSub) & isfinite(p5_sub) & isfinite(p95_sub) & ...
                        (meanSub > 0) & (p5_sub > 0) & (p95_sub > 0);
            if nnz(validBand) >= 2
                xb = x_sub(validBand);
                fill([xb, fliplr(xb)], [p95_sub(validBand)', fliplr(p5_sub(validBand)')], ...
                     [0.85 0.85 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.6, ...
                     'DisplayName', 'Ensemble 95% Bounds (p5-p95)');
            end

            % Model mean curve across all subsections
            plot(x_sub, meanSub, 'r-', 'LineWidth', 1.5, ...
                 'DisplayName', 'Model Mean (G_{paleo} / G_{sr})');

            % Paleo targets with 1-sigma error bars at their subsection indices
            validSite = isfinite(subOfSite) & subOfSite >= 1 & subOfSite <= numSub;
            if any(validSite)
                x_sites = subOfSite(validSite);
                y_sites = paleoTarget(pIdx(validSite));
                if isfield(targets, 'paleoStd') && ~isempty(targets.paleoStd) && ...
                        numel(targets.paleoStd) >= max(pIdx)
                    errVec = max(targets.paleoStd(pIdx(validSite)), 0);
                    errorbar(x_sites, y_sites, errVec(:), 'go', 'MarkerFaceColor', 'g', ...
                             'LineWidth', 1.3, 'DisplayName', 'Paleo Targets');
                else
                    plot(x_sites, y_sites, 'go', 'MarkerFaceColor', 'g', 'LineWidth', 1.3, ...
                         'DisplayName', 'Paleo Targets');
                end
            end

            set(gca, 'YScale', 'log');
            grid on; box on;
            title('Paleoseismic Rate Match & Ensemble Stability', 'FontSize', 12, 'FontWeight', 'bold');
            ylabel('Event Rate (events/yr)', 'FontSize', 11, 'FontWeight', 'bold');
            xlabel('Subsection Index', 'FontSize', 11, 'FontWeight', 'bold');
            xlim([1, max(numSub, 1)]);
            legend('Location', 'northeastoutside');
        end
    end
