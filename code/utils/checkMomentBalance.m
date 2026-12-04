function checkMomentBalance(bestRates, invData, subsectionData, targets, params)
% CHECKMOMENTBALANCE - Rigorous seismic moment rate budget check against [Min, Max] box constraints.
%
% Moment apportioning: each rupture's moment (invData.Mo) is distributed to
% the faults it touches in proportion to the SEISMOGENIC area fraction
% (consistent with the Mw computation, which uses creep-reduced areas).
%
% Compliance is checked BOTH globally and PER FAULT: a global match can hide
% compensating errors (one fault over-releasing, another under-releasing).

    fprintf('⚖️ Calculating Seismic Moment Rate Budget Allocation...\n');

    mu = params.mu;
    faultNames = unique(subsectionData.FaultName, 'stable');
    numFaults = numel(faultNames);

    budgetMin  = zeros(numFaults, 1);
    budgetMax  = zeros(numFaults, 1);
    modelTotal = zeros(numFaults, 1);

    % --- Select the proper rates vector (Prefer Best-of-Best over Mean) ---
    if isstruct(bestRates)
        if isfield(bestRates, 'bestOfBest') && ~isempty(bestRates.bestOfBest)
            ratesToUse = bestRates.bestOfBest;
            fprintf('ℹ️ Using bestOfBest solution for physical moment balance.\n');
        elseif isfield(bestRates, 'mean') && ~isempty(bestRates.mean)
            ratesToUse = bestRates.mean;
            fprintf('⚠️ Warning: bestOfBest not found. Using ensemble mean (Note: mean might violate non-linear constraints).\n');
        else
            error('bestRates structure does not contain valid rate fields.');
        end
    else
        ratesToUse = bestRates;
        fprintf('ℹ️ Using raw rates vector for moment balance.\n');
    end
    ratesToUse = ratesToUse(:);

    % Extract coupling-related columns from subsectionData
    assert(all(ismember({'Coupling','Aseismicity'}, subsectionData.Properties.VariableNames)), ...
        'subsectionData must contain Coupling and Aseismicity');
    aseismicFactor = subsectionData.Aseismicity;

    % --- Precompute seismogenic areas and rupture-level totals (ONCE) ---
    A_seis_km2 = subsectionData.Area_km2 .* (1 - aseismicFactor);   % km2, creep-reduced
    A_rup_km2  = invData.Gsr * A_seis_km2;                          % total seismogenic area per rupture

    % --- 1+2. Per-fault budget range and model release ---
    for i = 1:numFaults
        subIdx = find(strcmp(subsectionData.FaultName, faultNames{i}));

        % 1. Seismic Moment Budget Range [Min, Max] (Creep & Aseismicity Consistent)
        seismogenic_areas_m2 = A_seis_km2(subIdx) * 1e6;
        budgetMin(i) = sum(seismogenic_areas_m2 .* targets.minSR(subIdx)) * mu;
        budgetMax(i) = sum(seismogenic_areas_m2 .* targets.maxSR(subIdx)) * mu;

        % Sanity: min > max here means corrupted upstream data — fail loudly,
        % never swap silently (loadInversionConstraints already validated inputs).
        if budgetMin(i) > budgetMax(i)
            error(['checkMomentBalance: budgetMin > budgetMax for fault "%s". ' ...
                   'Upstream targets.minSR/maxSR are corrupted — do not trust this run.'], ...
                   faultNames{i});
        end

        % 2. Model Output: rupture moment apportioned by seismogenic area fraction
        A_on_f = invData.Gsr(:, subIdx) * A_seis_km2(subIdx);       % area of rupture lying on fault i
        modelTotal(i) = sum(ratesToUse .* invData.Mo(:) .* (A_on_f ./ A_rup_km2));
    end

    % --- 3. Visualization ---
    figure('Name', 'Seismic Moment Rate Range Allocation', 'Color', 'w');

    x = 1:numFaults;

    % A. Errorbar representing the allowable [Min, Max] Geological Target Range
    budgetMid = (budgetMin + budgetMax) / 2;
    errLow  = budgetMid - budgetMin;
    errHigh = budgetMax - budgetMid;

    hErr = errorbar(x, budgetMid, errLow, errHigh, 'vertical', 'o', ...
                    'Color', [0.2 0.4 0.6], 'MarkerFaceColor', [0.2 0.4 0.6], ...
                    'LineWidth', 1.5, 'CapSize', 6, ...
                    'DisplayName', 'Geological Seismic Target Range [Min, Max]');
    hold on;

    % B. Model Output Marker (red = out of range, per-fault)
    tolerance = 0.05;  % 5% numerical tolerance
    inRange = (modelTotal >= budgetMin * (1 - tolerance)) & ...
              (modelTotal <= budgetMax * (1 + tolerance));

    hModel = plot(x(inRange), modelTotal(inRange), 'gs', 'MarkerSize', 8, ...
                  'MarkerEdgeColor', [0 0.5 0], 'MarkerFaceColor', [0 0.7 0], ...
                  'LineWidth', 1.5, 'DisplayName', 'Model Release (within range)');
    hBad = [];
    if any(~inRange)
        hBad = plot(x(~inRange), modelTotal(~inRange), 'rs', 'MarkerSize', 9, ...
                    'MarkerEdgeColor', 'r', 'MarkerFaceColor', 'r', ...
                    'LineWidth', 1.5, 'DisplayName', 'Model Release (OUT of range)');
    end

    % Formatting
    set(gca, 'XTick', 1:numFaults, 'XTickLabel', faultNames, 'XTickLabelRotation', 45);
    ylabel('Seismic Moment Rate [N-m/yr]', 'FontSize', 11);
    title('Seismic Moment Rate: Tectonic vs Inversion', 'FontSize', 12);
    if isempty(hBad)
        legend([hErr, hModel], 'Location', 'northeast');
    else
        legend([hErr, hModel, hBad], 'Location', 'northeast');
    end
    grid on; box on;
    xlim([0.5, numFaults + 0.5]);

    % --- 4. Rigorous Range-Based Compliance Report (GLOBAL + PER FAULT) ---
    totalBudgetMin = sum(budgetMin);
    totalBudgetMax = sum(budgetMax);
    totalModel     = sum(modelTotal);

    fprintf('\n--- Global Seismic Moment Range Report ---\n');
    fprintf('Total Geological Seismic Range: [%.2e, %.2e] Nm/yr\n', totalBudgetMin, totalBudgetMax);
    fprintf('Total Model Seismic Release:    %.2e Nm/yr\n', totalModel);

    isGloballyCompliant = (totalModel >= totalBudgetMin * (1 - tolerance)) && ...
                          (totalModel <= totalBudgetMax * (1 + tolerance));

    if isGloballyCompliant
        fprintf('✅ Global Balance: Model release falls WITHIN the allowable geological target range.\n');
    else
        if totalModel < totalBudgetMin
            deficitPct = (1 - totalModel / totalBudgetMin) * 100;
            fprintf('⚠️ Warning: Model under-predicts the minimum seismic budget by %.1f%%.\n', deficitPct);
        else
            excessPct = (totalModel / totalBudgetMax - 1) * 100;
            fprintf('⚠️ Warning: Model over-predicts the maximum seismic budget by %.1f%%.\n', excessPct);
        end
    end

    % Per-fault compliance: a compliant global sum can hide compensating errors
    fprintf('\n--- Per-Fault Compliance Report (tolerance %.0f%%) ---\n', tolerance * 100);
    if all(inRange)
        fprintf('✅ All %d faults release moment WITHIN their individual target ranges.\n', numFaults);
    else
        badIdx = find(~inRange);
        fprintf('⚠️ %d of %d faults are OUT of their individual target range:\n', numel(badIdx), numFaults);
        for k = badIdx'
            if modelTotal(k) < budgetMin(k)
                pct = (1 - modelTotal(k) / budgetMin(k)) * 100;
                fprintf('   - %-25s UNDER by %6.1f%%  (model %.2e < min %.2e Nm/yr)\n', ...
                        faultNames{k}, pct, modelTotal(k), budgetMin(k));
            else
                pct = (modelTotal(k) / budgetMax(k) - 1) * 100;
                fprintf('   - %-25s OVER  by %6.1f%%  (model %.2e > max %.2e Nm/yr)\n', ...
                        faultNames{k}, pct, modelTotal(k), budgetMax(k));
            end
        end
        if isGloballyCompliant
            fprintf(['   ⚠️ NOTE: the GLOBAL budget is compliant — per-fault violations are ' ...
                     'compensating each other. Check the inversion weights/constraints.\n']);
        end
    end
end
