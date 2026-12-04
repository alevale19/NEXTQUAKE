%% NEXTQUAKE - Main Processing Script
clc; clear; close all;
set(groot, 'DefaultFigureWindowStyle', 'docked');
addpath('./utils');

runTimestamp = string(datetime('now', 'Format', 'yyyy-MM-dd_HH-mm-ss'));
logFileName = sprintf('NEXTQUAKE_Log_%s.txt', runTimestamp);
diary(logFileName);
diary on;

%% 1. INITIALIZATION & PARAMETERS
params = getModelParameters();
if isempty(params), diary off; return; end

% Write all GUI/model parameters and seed status only to the log file (not Command Window)
diary off;
fidLog = fopen(logFileName, 'a');
if fidLog > 0
    fprintf(fidLog, '\n================ MODEL PARAMETERS (GUI / CONFIG) ================\n');
    fprintf(fidLog, '%s\n', evalc('disp(params)'));
    if isfield(params, 'seed') && ~isempty(params.seed)
        fprintf(fidLog, 'Random seed configured: %s\n', mat2str(params.seed));
    else
        fprintf(fidLog, 'WARNING: params.seed is missing or empty! Results will NOT be strictly reproducible across runs.\n');
    end
    fprintf(fidLog, '================================================================\n\n');
    fclose(fidLog);
else
    warning('⚠️ Unable to open log file "%s" to record parameters.', logFileName);
end
diary on;

% Define common paths for saving/loading
[filepath, name, ~] = fileparts(params.saveFile);
invDataPath = fullfile(filepath, [name, '_InvData.mat']);

%% 2. DATA SOURCE DECISION (Load vs Generate)
if ~isempty(params.preloadedData)
    fprintf('📂 Loading specified pre-processed data: %s\n', params.preloadedData);
    S = load(params.preloadedData, 'invData', 'subsectionData', 'faultResults', ...
             'A_S2S', 'All_Rupture_Candidates', 'constraints');
    invData                = S.invData;
    subsectionData         = S.subsectionData;
    faultResults           = S.faultResults;
    A_S2S                  = S.A_S2S;
    All_Rupture_Candidates = S.All_Rupture_Candidates;
    constraints            = S.constraints;
    clear S;
    runFullPipeline = false;

    % Check consistency of geometric and constraint parameters against saved catalogue
    checkFields = {'forecastMw','maxMw','maxAspectRatio','minSubs', ...
                   'maxGapShallow','maxGapDeep','maxAzDiff','maxRakeDiff','maxDipDiff', 'b_val','MoRateReduction'};
    Sp = load(params.preloadedData, 'params');
    for cf = checkFields
        fname = cf{1};
        if isfield(Sp.params, fname) && isfield(params, fname) && ~isequal(Sp.params.(fname), params.(fname))
            warning('⚠️ Parameter "%s" differs from the one used to generate the preloaded data (saved: %s | current: %s). The CURRENT value may not affect preloaded fields unless regenerated.', ...
                     fname, mat2str(Sp.params.(fname)), mat2str(params.(fname)));
        end
    end
    clear Sp;
else
    runFullPipeline = true;
end

%% 3. RUPTURE GENERATION PIPELINE
if runFullPipeline
    fprintf('🚀 Starting FULL NEXTQUAKE processing pipeline...\n');
    
    % --- A. Geometry & Discretization ---
    L_sub = seismicScalingEngine(params.forecastMw, 'Mw2Length', params.faultMechanism);
    faultResults = processFaultDatabase(params.Faultdata, params, L_sub);
    if isempty(faultResults), error('❌ Fault processing failed.'); end
    subsectionData = computeSubsectionCentroids(faultResults, params.timeSettings, params);
    
    % --- B. Connectivity & Graph Building ---
    faultResults = groupFaultSystems(faultResults, params);
    A_S2S = computeS2SMatrix(faultResults, subsectionData, params);
    
    % --- C. Rupture Generation ---
    fprintf('\n🧱 Generating Rupture Catalog...\n');
    genTimer = tic;
    All_Elementary_Ruptures = generateElementaryRuptures(faultResults, subsectionData, params);
    All_Final_Ruptures = generateMultiFaultRuptures(All_Elementary_Ruptures, subsectionData, A_S2S, params);
    fprintf('✅ Catalog Generation Complete in %.2f seconds.\n', toc(genTimer));
  
    % --- D. Prepare Data for Inversion ---
    cols = {'Mw', 'Area', 'Global_IDs'};
    if isempty(All_Final_Ruptures) || height(All_Final_Ruptures) == 0
        fprintf('ℹ️ No complex multi-fault ruptures found. Using elementary ruptures only.\n');
        All_Rupture_Candidates = All_Elementary_Ruptures(:, cols);
    else
        All_Rupture_Candidates = [All_Elementary_Ruptures(:, cols); All_Final_Ruptures(:, cols)];
    end
    
    All_Rupture_Candidates.Rup_Index = (1:height(All_Rupture_Candidates))';
    
    % Map subsections and calculate total fault area early
    for i = 1:length(faultResults)
        matchedRows = strcmp(subsectionData.FaultName, faultResults(i).Name);
        faultResults(i).GlobalSubIndices = subsectionData.Global_ID(matchedRows);
        faultResults(i).TotalArea_km2 = sum(subsectionData.Area_km2(matchedRows));
    end
    
    % Load Constraints (Slip Rates, Paleo, MFD from files...)
    constraints = loadInversionConstraints(subsectionData, params);
    invData = prepareInversionData(All_Rupture_Candidates, subsectionData, constraints, params);
   
    % --- E. Save for Future Use ---
    save(invDataPath, 'invData', 'subsectionData', 'faultResults', 'params', 'A_S2S', 'All_Rupture_Candidates', 'constraints', '-v7.3');
    fprintf('💾 Pre-processed data saved to: %s\n', invDataPath);
end

% Consistency assertions for both full pipeline and preloaded data
assert(isequal(subsectionData.Global_ID, (1:height(subsectionData))'), ...
    'Global_ID does not match the row index in subsectionData.');
assert(isequal([faultResults.Fault_ID]', (1:numel(faultResults))'), ...
    'Fault_ID does not match the position in faultResults.');
if ismember('Aseismicity', subsectionData.Properties.VariableNames) && isfield(invData, 'Gsr')
    A_seis = invData.Gsr * (subsectionData.Area_km2 .* (1 - subsectionData.Aseismicity));
    assert(all(abs(All_Rupture_Candidates.Area ./ A_seis - 1) < 1e-6), ...
        'Rupture Area is not the seismogenic area sum: creep convention violated.');
end

%% 4. INVERSION CONSTRAINTS & TARGETS
% Setup Inversion Targets
targets = setupInversionTargets(invData, subsectionData, All_Rupture_Candidates, constraints, params);

%this is just a double-check
if isfield(targets, 'mfdTarget') && any(~isfinite(targets.mfdTarget))
    badBins = find(~isfinite(targets.mfdTarget));
    error('❌ targets.mfdTarget contains %d non-finite values (bins: %s). Check the slip rates and the magnitude range of the catalogue.', ...
          numel(badBins), mat2str(targets.mfdBins(badBins)', 3));
end

%% 5. INITIALIZE RATES & TEST FAST ENERGY INTEGRITY
rates = zeros(invData.numRuptures, 1);

% Initialize state for Fast Delta-Energy Updating engine
initialState = initEnergyState(rates, invData, targets);

fprintf('\n⚡ Initial Energy Test:\n');
fprintf('   Total Energy: %.2e (SR: %.2e, MFD: %.2e, Paleo: %.2e, LocalMFD: %.2e, Seg: %.2e, L2: %.2e)\n\n', ...
        initialState.totalEnergy, initialState.energySR, initialState.energyMFD, ...
        initialState.energyPaleo, initialState.energyLocalMFD, initialState.energySeg, initialState.energyL2);

if isnan(initialState.totalEnergy)
    error('❌ Initial Energy computed as NaN! Please verify targets.mfdTarget and rupture Mw boundaries.');
end

%% 6. LAUNCH SIMULATED ANNEALING
[bestRates, energyHistory] = runSimulatedAnnealing(invData, targets, params, faultResults);

% save results
varsToSave = {'bestRates', 'energyHistory', 'targets', 'params'};
if exist('outputs', 'var')
    varsToSave{end+1} = 'outputs';
end
save(fullfile(filepath, [name, '_Results.mat']), varsToSave{:}, '-v7.3');

%% 7. VISUALIZATION & QUALITY CHECK
fprintf('\n📊 Launching Visualizations...\n');

% Geometry, Clusters & Connectivity
plotFaultSystem(faultResults, params); 
plotCentroids3D(faultResults, subsectionData); 
plotS2SConnections(faultResults, subsectionData, A_S2S); 
plotSubsectionsTelapsMap(faultResults, subsectionData)

% Magnitude-Frequency Distribution
plotMFDComparison(bestRates, invData, targets, params); 

% Tectonic Moment Budget Check
checkMomentBalance(bestRates, invData, subsectionData, targets, params); 

% Post-processing BPT & Hazard Output Maps
outputs = processAnnealingResults(bestRates, invData, faultResults, subsectionData, params);
plotInversionAnalysisMaps(outputs, faultResults, subsectionData, invData, bestRates, params, targets);

% Multi-Fault Cascades & Interaction Diagnostics
% analyzeFaultCoRupturePairs(faultResults, subsectionData, invData, bestRates, params);
% analyzeComplexMultiFaultClusters(faultResults, subsectionData, invData, bestRates, params);
% reportMultiFaultContribution(faultResults, subsectionData, invData, bestRates, params);

% Global Participation Map 
%false = poisson %true = BPT
% plotGlobalParticipationM_vs_Sub(outputs, invData, bestRates, subsectionData, true, params, targets);
% plotGlobalParticipationM_vs_Sub(outputs, invData, bestRates, subsectionData, false, params, targets);


%% 8. AUTOMATICALLY SAVE ALL OPEN FIGURES (PNG & SVG)
answer = strtrim(input('\n💾 Do you want to save all open figures (PNG & SVG)? [Y/N]: ', 's'));
if isempty(answer) || any(strcmpi(answer, {'y', 'yes', 's', 'si', 'sì'}))
    outputFolder = fullfile('Output', 'Plot');
    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
        fprintf('📁 Created directory: %s\n', outputFolder);
    end

    % Retrieve handles of all open figures
    openFigures = findobj('Type', 'figure');

    if ~isempty(openFigures)
        fprintf('💾 Saving %d open figures to %s...\n', length(openFigures), outputFolder);

        for f = 1:length(openFigures)
            figHandle = openFigures(f);

            % Get figure name or generate a default one
            figName = get(figHandle, 'Name');
            if isempty(figName)
                figName = sprintf('Figure_%d', figHandle.Number);
            else
                % Sanitize string for valid filesystem characters
                figName = strrep(figName, ' ', '_');
                figName = regexprep(figName, '[^\w\.-]', '');
            end

            % Save PNG (Raster, 300 DPI)
            pngPath = fullfile(outputFolder, [figName, '.png']);
            exportgraphics(figHandle, pngPath, 'Resolution', 300);

            % Save SVG (Vector Graphics for high-quality publication)
            svgPath = fullfile(outputFolder, [figName, '.svg']);
            exportgraphics(figHandle, svgPath, 'ContentType', 'vector');
        end

        fprintf('✅ All figures successfully saved in PNG and SVG formats.\n');
    else
        fprintf('ℹ️ No open figures found to save.\n');
    end
else
    fprintf('⏭️ Skipping figure export as requested.\n');
end

%% 9. FINAL COMMAND PROMPT (Optional Exports)
fprintf('\n================ FINAL POST-RUN COMMANDS ================\n');
fprintf('Optional actions available:\n');
fprintf('  oq       -> Export OpenQuake input files (exportInputToOpenQuake)\n');
fprintf('  localMFD -> Save individual fault MFD plots (plotLocalMFD)\n');
fprintf('  rupPlot  -> Save all ruptures plot (save_all_ruptures_SD_Batched)\n');
fprintf('  all      -> Run all optional actions above\n');
fprintf('  [Enter]  -> Finish and exit\n');

cmdLine = strtrim(lower(input('👉 Enter command(s): ', 's')));

if ~isempty(cmdLine) && ~ismember(cmdLine, {'q', 'quit', 'exit', 'n', 'no'})
    tokens = strtrim(strsplit(cmdLine, {',', ';', ' '} ));
    tokens = tokens(~cellfun(@isempty, tokens));

    runAll = any(strcmp(tokens, 'all'));
    doOQ       = runAll || any(strcmp(tokens, 'oq'));
    doLocalMFD = runAll || any(strcmp(tokens, 'localmfd'));
    doRupPlot  = runAll || any(strcmp(tokens, 'rupplot'));

    if doOQ
        if exist('outputs', 'var')
            exportInputToOpenQuake(bestRates, outputs, invData, All_Rupture_Candidates, faultResults, params, subsectionData);
        else
            warning('⚠️ "outputs" struct not found in workspace. Skipping exportInputToOpenQuake.');
        end
    end

    if doLocalMFD
        plotLocalMFD(bestRates, invData, targets, subsectionData, params);
    end

    if doRupPlot
        if exist('All_Final_Ruptures', 'var') && ~isempty(All_Final_Ruptures)
            save_all_ruptures_SD_Batched(All_Final_Ruptures, subsectionData);
        else
            warning('⚠️ All_Final_Ruptures not in workspace (e.g. preloaded data). Skipping save_all_ruptures_SD_Batched.');
        end
    end

    if ~doOQ && ~doLocalMFD && ~doRupPlot
        warning('⚠️ Unknown command "%s". Nothing executed.', cmdLine);
    end
else
    fprintf('⏭️ No additional export commands executed.\n');
end

fprintf('===========================================================\n');
fprintf('📝 Command Window log saved to: %s\n', logFileName);
diary off;
