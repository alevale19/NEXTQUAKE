function outputs = processAnnealingResults(bestRates, invData, faultResults, subsectionData, params)
    fprintf('🧮 Processing Simulated Annealing results...\n');
    
    if nargin < 5, params = struct(); end
    if isfield(params, 'forTwind'), t = params.forTwind; else, t = 30; end
    if isfield(params, 'forecastMw'), mw_lim = params.forecastMw; else, mw_lim = 6; end
    if ~isfield(params, 'currentYear'), params.currentYear = year(datetime('now')); end
    if ~isfield(params, 'rateThr') || isempty(params.rateThr) || params.rateThr <= 0
        params.rateThr = 1e-8;
    end
    
    if isfield(bestRates, 'bestOfBest') && ~isempty(bestRates.bestOfBest)
        refRates = bestRates.bestOfBest(:);
    else
        refRates = bestRates.mean(:);
        fprintf('⚠️ Warning BPTf: bestOfBest not found. Using ensemble mean (Note: mean might violate non-linear constraints).\n');
    end

    numSubsections = height(subsectionData);
    numFaults = length(faultResults);
    numRuptures = length(refRates);
    logicalGsr = invData.Gsr > 0;
    hasRupSubs = isfield(invData, 'rupSubs');   % precomputed by addInversionAuxData (fast)
    
    % --- Step 0: Load Magnitude-Dependent CV Values ---
    cvMap = [];
    if isfield(params, 'CV') && ~isempty(params.CV) && exist(params.CV, 'file')
        try
            cvTable = readtable(params.CV, 'FileType', 'text');
            if width(cvTable) >= 3
                cvMap = table2array(cvTable(:, 1:3)); % [minMw, maxMw, CV]
            end
        catch
            fprintf('⚠️ Warning: Could not parse CV file. Falling back to default UCERF3 CV values.\n');
        end
    end
    
% --- Step 0.1: Configure Open History Interval (TH) ---
    TH = 0;
    if isfield(params, 'opHistInt') && ~isnan(params.opHistInt) && params.opHistInt ~= 0
        % If opHistInt is provided, it can be an AD year (e.g., 1875) 
        % or a BC year (e.g., -500). Compute the total elapsed duration (TH) up to currentYear.
        TH = params.currentYear - params.opHistInt;
        
        % Safety check: ensure TH is never negative
        if TH < 0
            TH = 0;
        end
    end
    
    % --- Step 1: Rupture-Level BPT & Gain Calculation (UCERF3-TD 3-Case Framework) ---
    rupGain = ones(numRuptures, 1);
    rupBPTProb = zeros(numRuptures, 1);
    bestRates_BPT = refRates(:);
    
    id_warn = 'MATLAB:integral:MaxIntervalCountReached';
    warning('off', id_warn);
    warning('off', 'MATLAB:integral:NonFiniteValue');
   
    cleanupWarn = onCleanup(@() cellfun(@(w) warning('on', w), ...
    {'MATLAB:integral:MaxIntervalCountReached', 'MATLAB:integral:NonFiniteValue'}));
    
    secAreas = subsectionData.Area_km2;
    subTelaps = subsectionData.Telaps;
    
    % Extract subsection recurrence intervals (mu_s = 1 / rate_s)
    subEventRate_Poisson_base = (refRates(:)' * logicalGsr)';
    subTmean = 1 ./ subEventRate_Poisson_base;
    
    % --- Extract rupture magnitudes ---
    ruptureMw = invData.Mw(:);

    nBPTFallback = 0;
    for r = 1:numRuptures
        didFallback = false;
        f_r = refRates(r);
        if f_r == 0, continue; end
        
        mw_r = ruptureMw(r);
        if hasRupSubs, subInvolved = invData.rupSubs{r}; else, subInvolved = find(logicalGsr(r, :)); end
        if isempty(subInvolved), continue; end
        
        areas = secAreas(subInvolved);
        mu_sub = subTmean(subInvolved);
        mu_sub(isnan(mu_sub) | mu_sub <= 0) = 1 / params.rateThr;
        
        % UCERF3 Eq. 3: Conditional recurrence interval for rupture r (mu_r_cond)
        sum_mu_A = sum(mu_sub .* areas);
        sum_A = sum(areas);
        if sum_A <= 0, continue; end
        mu_r_cond = sum_mu_A / sum_A;
        
        % Poisson probability based on conditional recurrence interval (denominator for Eq. 15 bracket)
        P_poisson_cond = 1 - exp(-t / mu_r_cond);
        
        % Determine CV based on magnitude and compute lambda
        cv_r = getMagnitudeCV(mw_r, cvMap);
        lambda_r = mu_r_cond / (cv_r^2);
        
        % BPT Distribution functions (Direct time-based inverse gaussian)
        cdfBPT_time = @(T) cdf('inversegaussian', T, mu_r_cond, lambda_r);
        
        telaps_in = subTelaps(subInvolved);
        knownIdx = ~isnan(telaps_in);
        
        Ak = sum(areas(knownIdx));
        Au = sum(areas(~knownIdx));
        Atot = Ak + Au;
        
        % P_bpt = P_poisson_cond; % default fallback
        
        %% --- 3-BRANCH UCERF3-TD LOGIC ---
        if all(knownIdx)
            % --- CASE 1: All elapsed times known ---
            eta_k = sum((telaps_in(knownIdx) ./ mu_sub(knownIdx)) .* areas(knownIdx)) / Ak;
            T_eval = eta_k * mu_r_cond;
            
            q1 = cdfBPT_time(T_eval);
            q2 = cdfBPT_time(T_eval + t);
            
            if q1 < 0.999999
                P_bpt = (q2 - q1) / max(1 - q1, 1e-12);
            else
                P_bpt = 1.0;
            end
            
        elseif ~any(knownIdx)
            % --- CASE 2: All elapsed times unknown ---
            TH_scaled = max(0, TH);
            S_func = @(T) max(0, 1 - cdfBPT_time(T));
            
            if TH_scaled > 0
                denom = integral(S_func, TH_scaled, inf, 'RelTol', 1e-4, 'AbsTol', 1e-4);
                num = integral(S_func, TH_scaled, TH_scaled + t, 'RelTol', 1e-4, 'AbsTol', 1e-4);
                if denom > 0
                    P_bpt = num / denom;
                else
                    P_bpt = P_poisson_cond;
                end
            else
                q_unk = integral(S_func, 0, t, 'RelTol', 1e-4, 'AbsTol', 1e-4);
                P_bpt = q_unk / mu_r_cond;
            end
            
        else
            % --- CASE 3: Mixed known and unknown elapsed times (Rigorous UCERF3) ---
            % 1. Known part normalized time eta_k
            eta_k = sum((telaps_in(knownIdx) ./ mu_sub(knownIdx)) .* areas(knownIdx)) / Ak;
            
            % 2. Conditional recurrence interval for the UNKNOWN portion (mu_u_cond)
            mu_sub_u = mu_sub(~knownIdx);
            areas_u = areas(~knownIdx);
            sum_mu_A_u = sum(mu_sub_u .* areas_u);
            sum_A_u = sum(areas_u);
            
            if sum_A_u > 0
                mu_u_cond = sum_mu_A_u / sum_A_u;
            else
                mu_u_cond = mu_r_cond;
            end
            
            % 3. BPT distribution functions for the unknown portion using mu_u_cond
            lambda_u = mu_u_cond / (cv_r^2);
            cdfBPT_u = @(Tu) cdf('inversegaussian', Tu, mu_u_cond, lambda_u);
            S_func_u = @(Tu) max(0, 1 - cdfBPT_u(Tu));
            
            TH_scaled = max(0, TH);
            
            % 4. Normalization denominator for the unknown portion given Tu >= TH
            if TH_scaled > 0
                norm_denom_u = integral(S_func_u, TH_scaled, Inf, 'RelTol', 1e-5, 'AbsTol', 1e-5);
                if norm_denom_u <= 0, norm_denom_u = 1.0; end
                pdf_Tu_cond = @(Tu) S_func_u(Tu) / norm_denom_u;
            else
                norm_denom_u = mu_u_cond;
                pdf_Tu_cond = @(Tu) S_func_u(Tu) / norm_denom_u;
            end
            
            % 5. Rigorous integration up to Inf (replacing the arbitrary 15 * mu offset)
            lower_bound = max(0, TH_scaled);
            
            integrand = @(Tu) arrayfun(@(single_Tu) computeRigorousMixedProb(single_Tu, eta_k, Ak, Au, Atot, mu_r_cond, mu_u_cond, t, cdfBPT_time), Tu) .* pdf_Tu_cond(Tu);
            try
                % Integrating up to Inf with strict tolerances as per UCERF3 formulation
                P_bpt = integral(integrand, lower_bound, Inf, 'ArrayValued', true, 'RelTol', 1e-3, 'AbsTol', 1e-3);
            
            catch ME
            didFallback = true;
            P_bpt = P_poisson_cond;
            if nBPTFallback <= 5   % non inondare il log
                fprintf('   ⚠️ BPT Case-3 integral failed for rupture %d (Mw %.2f): %s\n', r, mw_r, ME.message);
            end
            end
        end

        if ~isfinite(P_bpt) || P_bpt < 0
            didFallback = true;
            P_bpt = P_poisson_cond;
        end
        
    if P_bpt > 1, P_bpt = 1; end

    if didFallback
            nBPTFallback = nBPTFallback + 1;
    end
        
        rupBPTProb(r) = P_bpt * (mu_r_cond * f_r);

    % UCERF3 average rupture probability gain over forecast duration ΔT:
    % gain_r = P_BPT,r / (ΔT / mu_r_cond)
        expectedEvents = t / mu_r_cond;
        if expectedEvents > 0
            rupGain(r) = P_bpt / expectedEvents;
        else
            rupGain(r) = 1.0;
        end
        
        % UCERF3 time-dependent rupture rate: lambda_TD,r = lambda_longterm,r * gain_r
        bestRates_BPT(r) = f_r * rupGain(r);
    end
    
    if nBPTFallback > 0
    warning('⚠️ BPT: %d/%d ruptures fell back to Poisson due to numerical integration failure.', ...
            nBPTFallback, numel(find(refRates > 0)));
    end
    
    
   % --- Step 2: Subsection-level aggregation for Mw >= mw_lim ---

mwMask = ruptureMw >= mw_lim;

% Long-term subsection participation rate from qualifying ruptures only
subEventRate_Poisson = (refRates(mwMask)' * logicalGsr(mwMask, :))';

% Time-dependent subsection participation rate from qualifying ruptures only
subEventRate_BPT = (bestRates_BPT(mwMask)' * logicalGsr(mwMask, :))';

% Probability that the subsection participates in one or more
% Mw >= mw_lim ruptures during forecast duration t
subPoissonProb = 1 - exp(-t * subEventRate_Poisson);
subBPTProb     = 1 - exp(-t * subEventRate_BPT);

subGain = ones(numSubsections, 1);

validGainIdx = subPoissonProb > 0;
subGain(validGainIdx) = subBPTProb(validGainIdx) ./ subPoissonProb(validGainIdx);
    
% --- Step 3: Parent Fault level aggregation ---
    faultParticipationRate_Poisson = zeros(numFaults, 1);
    faultParticipationRate_BPT     = zeros(numFaults, 1);
    faultPoissonProb               = zeros(numFaults, 1);
    faultBPTProb                   = zeros(numFaults, 1);
    
    for nf = 1:numFaults
        % ruptures touching fault nf (Fault_ID == position in faultResults)
        if isfield(invData, 'faultRuptureIndices')
            rupMask = false(numRuptures, 1);
            rupMask(invData.faultRuptureIndices{nf}) = true;
            rupMask = rupMask & mwMask;
        else
            subIdx = find(subsectionData.Fault_ID == nf);
            if isempty(subIdx), continue; end
            rupMask = mwMask & any(logicalGsr(:, subIdx), 2);
        end
        
        faultParticipationRate_Poisson(nf) = sum(refRates(rupMask));
        faultParticipationRate_BPT(nf)     = sum(bestRates_BPT(rupMask));
        
        faultPoissonProb(nf) = 1 - exp(-t * faultParticipationRate_Poisson(nf));
        faultBPTProb(nf)     = 1 - exp(-t * faultParticipationRate_BPT(nf));
    end
    
    % --- Step 4: Output Structure ---
    outputs = struct();
    outputs.bestRates_BPT = bestRates_BPT; 
    outputs.RuptureGains = rupGain;
    
    outputs.Subsections = table((1:numSubsections)', subEventRate_Poisson_base(:), subEventRate_Poisson(:), subTmean(:), ...
        subPoissonProb(:), subBPTProb(:), subGain(:), ...
        'VariableNames', {'Subsection_ID', 'ParticipationRate_All', 'ParticipationRate_MwLim', 'Tmean', 'PoissonProb', 'BPT_TimeDependentProb', 'Gain'});
        
    outputs.Faults = table({faultResults.Name}', faultParticipationRate_Poisson, faultParticipationRate_BPT, ...
        faultPoissonProb, faultBPTProb, ...
        'VariableNames', {'FaultName', 'ParticipationRate', 'BPTRate', 'PoissonProb', 'BPT_TimeDependentProb'});
end

% --- Helper function for Case 3 (Mixed Probability Evaluation) ---
function p_val = computeRigorousMixedProb( ...
    Tu_val, eta_k, Ak, Au, Atot, ...
    mu_r_cond, mu_u_cond, t, cdfBPT_time)

    eta_u = Tu_val / mu_u_cond;

    eta_r_mixed = (Au * eta_u + Ak * eta_k) / Atot;
    T_eval_mixed = eta_r_mixed * mu_r_cond;

    q1 = cdfBPT_time(T_eval_mixed);
    q2 = cdfBPT_time(T_eval_mixed + t);

    if q1 < 0.999999
        p_val = (q2 - q1) / max(1 - q1, 1e-12);
    else
        p_val = 1.0;
    end
end

% --- Helper function for Magnitude-Dependent CV ---
function val = getMagnitudeCV(mw, cvMap)
    if ~isempty(cvMap)
        match = find(mw >= cvMap(:,1) & mw < cvMap(:,2));
        if isempty(match) && mw >= max(cvMap(:,2))
            match = size(cvMap, 1);
        end
        if ~isempty(match)
            val = cvMap(match(1), 3);
            return;
        end
    end
    % UCERF3 Table 1 default fallback values based on Magnitude
    if mw <= 6.7
        val = 0.5;
    elseif mw <= 7.2
        val = 0.4;
    elseif mw <= 7.7
        val = 0.3;
    else
        val = 0.2;
    end
end
