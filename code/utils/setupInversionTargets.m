function targets = setupInversionTargets(invData, subsectionData, All_Rupture_Candidates, constraints, params)
% SETUPINVERSIONTARGETS - Prepares target vectors, MFD bins, and weights for SA.
% This version includes Local MFD (b-values), Paleo rates, and Segmentation weights.

fprintf('🎯 Finalizing Inversion Targets...\n');

%% 1. SLIP RATE TARGETS (seismic = geological * coupling)
assert(all(ismember({'Coupling','Aseismicity'}, subsectionData.Properties.VariableNames)), ...
    'subsectionData must contain Coupling and Aseismicity');
coupling       = subsectionData.Coupling;
aseismicFactor = subsectionData.Aseismicity;

targets.minSR = constraints.minSR .* coupling;
targets.maxSR = constraints.maxSR .* coupling;
targets.stdSR = constraints.stdSR .* coupling;

% Safety check: avoid division by zero or NaN
min_std = 0.00001; % 0.01 mm/yr
invalid_std = (targets.stdSR <= 0 | isnan(targets.stdSR));
if any(invalid_std)
    % Assign a 20% uncertainty if no std is provided
    targets.stdSR(invalid_std) = max((targets.minSR(invalid_std) + targets.maxSR(invalid_std))/2 * 0.2, min_std);
end

%% 2. PALEOSEISMIC TARGETS
% Initialize as empty so the inversion knows there are no paleo constraints
targets.paleoRate = [];
targets.paleoStd  = [];

% Check if paleoTargetIdx exists AND is not empty
if isfield(invData, 'paleoTargetIdx') && ~isempty(invData.paleoTargetIdx)
    
    % Only extract rates for subsections identified as paleo sites
    targets.paleoRate = constraints.paleoRate(invData.paleoTargetIdx);
    targets.paleoStd  = constraints.paleoStd(invData.paleoTargetIdx);
    
    % Safety check for Paleo Std (to avoid division by zero or NaN)
    invalid_p_std = (targets.paleoStd <= 0 | isnan(targets.paleoStd));
    if any(invalid_p_std)
        % Default to 20% uncertainty if std is missing or invalid
        targets.paleoStd(invalid_p_std) = targets.paleoRate(invalid_p_std) * 0.2;
    end
    
    fprintf('🎯 Paleo Targets set for %d sites.\n', numel(targets.paleoRate));
else
    fprintf('ℹ️ No Paleoseismic targets to set (optional file not provided).\n');
end

%% 3. LOCAL MFD TARGETS (b-values per subsection)
targets.localBValue = constraints.localBValue;

%% 4. REGIONAL MFD TARGET
if isfield(constraints, 'mfdData') && ~isempty(constraints.mfdData)
    % --- CASE A: CUSTOM MFD FILE EXISTS ---
    % Directly extract bins and rates from the input file without modifications
    fprintf('📊 Using Custom Regional MFD directly from input file columns.\n');
    
    targets.mfdBins = constraints.mfdData.magBin(:);   % Extract magnitude bins from file
    targets.mfdTarget = constraints.mfdData.rate(:); % Extract exact historical rates from file

    % (a) Check bin spacing consistency with params.mag_delta
    if isfield(params, 'mag_delta') && numel(targets.mfdBins) > 1
        binSteps = diff(targets.mfdBins);
        if any(abs(binSteps - params.mag_delta) > 1e-6)
            warning('setupInversionTargets:MFDBinSpacingMismatch', ...
                ['Custom MFD magBin spacing [min=%.4f, max=%.4f] differs from ' ...
                 'params.mag_delta (%.4f). MFD misfit and b-value estimates may be inconsistent.'], ...
                min(binSteps), max(binSteps), params.mag_delta);
        end
    end

    % (b) Sanity warning: detect likely cumulative rates instead of incremental bin rates
    if numel(targets.mfdTarget) > 2 && all(diff(targets.mfdTarget) <= 0) && ...
            (targets.mfdTarget(1) / max(targets.mfdTarget(end), eps)) > 50
        warning('setupInversionTargets:PossiblyCumulativeMFD', ...
            ['Custom MFD rates decrease monotonically across all bins (ratio %.1f:1). ' ...
             'Ensure rates are INCREMENTAL per magnitude bin, not CUMULATIVE rates.'], ...
            targets.mfdTarget(1) / max(targets.mfdTarget(end), eps));
    end
    
else
    % --- CASE B: NO MFD FILE FOUND (Energy-Balanced Truncated G-R) ---
    fprintf('📊 No MFD file found. Computing Energy-Balanced Truncated G-R Target on Catalog Range...\n');
    
    % --- Step A: Setup Constants ---
    shear_modulus = params.mu;
    MoRateReduction = params.MoRateReduction;
    bValue = params.b_val;  % Target b-value from the GUI (default 1.0)
    mag_delta = params.mag_delta;        % Magnitude bin width
    
    % --- Step B: Calculate True Seismic Moment Rate from Subsections ---
    L_m = subsectionData.Length_km * 1000; % Convert subsection length to meters
    W_m = subsectionData.Width_km * 1000;  % Convert original full width to meters
    
    % Extract nominal slip rates from constraints
    secSlipRate_m_yr = (targets.minSR + targets.maxSR) / 2; 
    
    % Seismic Moment Rate Calculation incorporating USGS NSHM Creep Treatment:
    % - Seismogenic Area is reduced by: (1 - aseismicFactor)
    % - Seismic Slip Rate is reduced by: secSlipRate_m_yr * coupling
    % This correctly implements the fractional reduction of seismic moment energy.
    secMoRate = shear_modulus .* (L_m .* (W_m .* (1 - aseismicFactor))) .* (secSlipRate_m_yr);
    totalMoRate = sum(secMoRate) * (1 - MoRateReduction);
    
    % --- Step C: Define Magnitude Range Exactly from Rupture Catalog ---
    minMag = min(All_Rupture_Candidates.Mw); 
    maxMag = max(max(All_Rupture_Candidates.Mw), max(invData.Mw));
    
    targets.mfdBins = (minMag : mag_delta : maxMag+mag_delta)';
    
    % Hanks & Kanamori (1979) Mw to Moment (Nm) conversion parameters
    c_hk = 1.5; f_hk = 9.05;
    % Upper truncation edge (e.g., top of the last bin, or maxMag + mag_delta if Mmax is above last bin)
    mMaxEdge = max(targets.mfdBins(end) + mag_delta / 2, maxMag);
    M_edges  = 10.^(c_hk .* [targets.mfdBins; mMaxEdge] + f_hk);
    M_bins = 10.^(c_hk .* targets.mfdBins + f_hk);
    Mt = 10^(c_hk * minMag + f_hk);
    Mxp = 10^(c_hk * mMaxEdge + f_hk); % Safety padding bin for Max Magnitude
    
    Beta = (2/3) * bValue;
    
   % --- Step D: Truncated Gutenberg-Richter Core Formulation ---
    % Exceedance rate above each edge M_edges(1..K) relative to Mxp
    exceedEdges = (((Mt ./ M_edges(1:end-1)).^Beta) - ((Mt ./ Mxp).^Beta)) ./ ...
                  (1 - (Mt ./ Mxp).^Beta);
    exceedNext  = (((Mt ./ M_edges(2:end)).^Beta)   - ((Mt ./ Mxp).^Beta)) ./ ...
                  (1 - (Mt ./ Mxp).^Beta);

    % Incremental rate strictly inside each bin [edge_k, edge_{k+1})
    Incremental = max(exceedEdges - exceedNext, 0);

    % Moment rate per bin using each bin's own moment M_bins (or midpoint moment)
    Incremental_Morate = Incremental .* M_bins;
    sumMo = sum(Incremental_Morate);
    if sumMo > 0
        Incremental_Morate_balanced = (Incremental_Morate .* totalMoRate) ./ sumMo;
        cons_tassi_ind = Incremental_Morate_balanced ./ M_bins;
    else
        cons_tassi_ind = Incremental;
    end

        % --- Step E: Target Assignment ---
    % Map the generated recurrence rates directly to the target vector structure
    targets.mfdTarget = cons_tassi_ind(:);
    
    fprintf('  -> Catalog Range: Mw %.1f to %.1f\n', minMag, maxMag);
    fprintf('  -> Total Seismic Moment Rate (Creep Balanced): %.2e Nm/yr\n', totalMoRate);
    fprintf('  -> Truncated G-R Target built successfully.\n');
end

numBins = numel(targets.mfdBins);

%% 5. RUPTURE-TO-BIN MAPPING (Optimization)
numRuptures = invData.numRuptures;
targets.rupBinIdx = zeros(numRuptures, 1);

% Check rupture magnitudes against MFD bin range (nearest-bin clamps out-of-range Mw)
belowMin = invData.Mw < min(targets.mfdBins) - 1e-9;
aboveMax = invData.Mw > max(targets.mfdBins) + 1e-9;

if any(belowMin) || any(aboveMax)
    warning('setupInversionTargets:RuptureOutOfMFDRange', ...
        ['%d ruptures have Mw outside mfdBins range [%.2f, %.2f] (%d below min, %d above max). ' ...
         'Nearest-bin assignment will pile them into edge bins and inflate boundary rates.'], ...
        nnz(belowMin | aboveMax), min(targets.mfdBins), max(targets.mfdBins), nnz(belowMin), nnz(aboveMax));
end

for i = 1:numRuptures
    [~, binIdx] = min(abs(targets.mfdBins - invData.Mw(i)));
    targets.rupBinIdx(i) = binIdx;
end

%% 6. INVERSION WEIGHTS (The "Knobs")
targets.weightMFD      = params.weightMFD;
targets.weightL2       = params.weightL2;
targets.weightPaleo    = params.weightPaleo;
targets.weightLocalMFD = params.weightLocalMFD;
targets.weightSeg      = params.weightSeg;

fid = subsectionData.Fault_ID;
nF  = max(fid);
targets.faultB = nan(nF, 1);
for f = 1:nF
    targets.faultB(f) = constraints.localBValue(find(fid == f, 1));
end
targets.useLocalMFD = targets.weightLocalMFD > 0 && any(~isnan(targets.faultB));


fprintf('✅ Targets ready: %d Slip Targets, %d Paleo Sites, %d MFD Bins.\n', ...
        sum(targets.maxSR > 0), numel(targets.paleoRate), numBins);
end
