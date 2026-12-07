function plotMFDComparison(bestRates, invData, targets, params)
% PLOTMFDCOMPARISON - Plots Model MFD vs Target MFD with 5th and 95th Percentile Bounds.
    fprintf('📊 Plotting MFD Comparison...\n');
    
    % Ensure bin vectors are column vectors
    bins = targets.mfdBins(:);
    numBins = numel(bins);
    
    % --- 1. HANDLE ENSEMBLE INPUT ---
    hasPercentiles = false;
    
    if isstruct(bestRates) && isfield(bestRates, 'matrix')
        ratesMatrix = bestRates.matrix;
        if ~isempty(ratesMatrix)
            numRealizations = size(ratesMatrix, 2);
            
            % A. Compute incremental rates for each ensemble realization
            incMatrix = zeros(numBins, numRealizations);
            for k = 1:numBins
                binMask = (targets.rupBinIdx == k);
                if any(binMask)
                    incMatrix(k, :) = sum(ratesMatrix(binMask, :), 1);
                end
            end
            
            % B. Compute cumulative rates for each individual realization
            cumMatrix = flipud(cumsum(flipud(incMatrix), 1));
            
            % C. Extract percentiles directly
            modelInc_mean = mean(incMatrix, 2);
            modelInc_p5   = prctile(incMatrix, 5, 2);
            modelInc_p95  = prctile(incMatrix, 95, 2);
            
            modelCum_mean = mean(cumMatrix, 2);
            modelCum_p5   = prctile(cumMatrix, 5, 2);   
            modelCum_p95  = prctile(cumMatrix, 95, 2);  
            
            hasPercentiles = true;
        else
            warning('   -> bestRates.matrix exists but is EMPTY!');
        end
    else
        fprintf('   -> Single realization / mean vector provided (no ensemble percentiles).\n');
    end
    
    if ~hasPercentiles
        if isstruct(bestRates)
            rates_mean = bestRates.mean(:);
        else
            rates_mean = bestRates(:);
        end
        
        modelInc_mean = zeros(numBins, 1);
        for k = 1:numBins
            binMask = (targets.rupBinIdx == k);
            if any(binMask)
                modelInc_mean(k) = sum(rates_mean(binMask));
            end
        end
        
        modelCum_mean = flipud(cumsum(flipud(modelInc_mean)));
        modelCum_p5   = modelCum_mean;
        modelCum_p95  = modelCum_mean;
        modelInc_p5   = modelInc_mean;
        modelInc_p95  = modelInc_mean;
    end
    
    % --- 2. CALCULATE TARGET CUMULATIVE MFD ---
    targetCumulative = flipud(cumsum(flipud(targets.mfdTarget(:))));
    
    % --- 3. GENERATE PLOTS ---
    figure('Name', 'MFD Comparison: Model vs Constraint', 'Color', 'w');
    
    % -----------------------------------------
    % SUBPLOT 1: INCREMENTAL RATES
    % -----------------------------------------
    subplot(2,1,1);
    bar(bins, modelInc_mean, 1, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', [0.4 0.4 0.4], 'DisplayName', 'Inversion (Mean)');
    hold on;
    
    if hasPercentiles
        m_inc   = max(modelInc_mean, 1e-8);
        p5_inc  = max(modelInc_p5, 1e-8);
        p95_inc = max(modelInc_p95, 1e-8);
        
        err_low  = max(0, m_inc - p5_inc);
        err_high = max(0, p95_inc - m_inc);
        
        errorbar(bins, m_inc, err_low, err_high, ...
            'k.', 'LineWidth', 1.2, 'CapSize', 4, 'DisplayName', 'p5-p95 range');
    end
    
    plot(bins, targets.mfdTarget(:), 'r-o', 'LineWidth', 2, 'MarkerSize', 5, 'DisplayName', 'Regional MFD');
    set(gca, 'YScale', 'log'); grid on; box on;
    ylabel('Incremental Annual Rate [1/yr]');
    title('Incremental Magnitude-Frequency Distribution (MFD)');
    legend('Location', 'northeast');
    xlim([min(bins)-0.15, max(bins)+0.15]);
    ylim(logYLimits([modelInc_mean; modelInc_p5; modelInc_p95; targets.mfdTarget(:)]));
    
    % -----------------------------------------
    % SUBPLOT 2: CUMULATIVE RATES
    % -----------------------------------------
    subplot(2,1,2);
    plot(bins, modelCum_mean, 'b-', 'LineWidth', 2.5, 'DisplayName', 'Inversion (Mean)');
    hold on;
    
    if hasPercentiles
        m_cum   = max(modelCum_mean, 1e-8);
        p5_cum  = max(modelCum_p5, 1e-8);
        p95_cum = max(modelCum_p95, 1e-8);
        
        xFill = [bins; flipud(bins)]';
        yFill = [p5_cum; flipud(p95_cum)]';
        
        plot(bins, p5_cum, ':', 'Color', [0.0 0.45 0.74], 'LineWidth', 1.2, 'HandleVisibility', 'off');
        plot(bins, p95_cum, ':', 'Color', [0.0 0.45 0.74], 'LineWidth', 1.2, 'HandleVisibility', 'off');
        
        fill(xFill, yFill, [0.0 0.45 0.74], 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'DisplayName', 'p5-p95 range');
    end
    
    plot(bins, targetCumulative, 'r--', 'LineWidth', 2, 'DisplayName', 'Regional MFD');
    
    set(gca, 'YScale', 'log'); grid on; box on;
    xlabel('Mw');
    ylabel('Cumulative Annual Rate [1/yr]');
    title('Cumulative Magnitude-Frequency Distribution (MFD)');
    legend('Location', 'northeast');
    xlim([min(bins)-0.15, max(bins)+0.15]);
    ylim(logYLimits([modelCum_mean; modelCum_p5; modelCum_p95; targetCumulative]));
    
    fprintf('✅ MFD Visualization complete.\n');
end

function lim = logYLimits(vals)
% Log-axis limits from the data (the previous fixed lower bound of 1e-6 hid low-seismicity models).
% Values <= 1e-8 are the plotting floor used above and are ignored.
    v = vals(isfinite(vals) & vals > 1e-8);
    if isempty(v), lim = [1e-6 1]; return; end
    hi = max(v) * 10;
    lo = max(10^floor(log10(min(v))), hi * 1e-9);
    if lo >= hi, lo = hi / 100; end
    lim = [lo hi];
end
