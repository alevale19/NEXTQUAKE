function save_all_ruptures_SD_Batched(All_Final_Ruptures, subsectionData, varargin)
% SAVE_ALL_RUPTURES_SD_BATCHED - Saves strike/dip (S_idx, -D_idx) views of ruptures
% in batched 3x4 PNG figures under './Output/Ruptures'.
%
% Optional name-value pairs:
%   'MinMw'       : scalar minimum Mw filter (default: -Inf)
%   'MaxRuptures' : max number of ruptures to plot after filtering (default: Inf)
%   'WarnCount'   : threshold above which a prompt/warning is shown (default: 500)

    p = inputParser;
    addParameter(p, 'MinMw', -Inf, @(x) isnumeric(x) && isscalar(x));
    addParameter(p, 'MaxRuptures', Inf, @(x) isnumeric(x) && isscalar(x) && x >= 1);
    addParameter(p, 'WarnCount', 500, @(x) isnumeric(x) && isscalar(x) && x >= 0);
    parse(p, varargin{:});

    minMw       = p.Results.MinMw;
    maxRuptures = p.Results.MaxRuptures;
    warnCount   = p.Results.WarnCount;

    if isempty(All_Final_Ruptures) || height(All_Final_Ruptures) == 0
        warning('save_all_ruptures_SD_Batched:NoRuptures', 'No ruptures to save!');
        return;
    end
    if isempty(subsectionData) || height(subsectionData) == 0
        warning('save_all_ruptures_SD_Batched:NoSubsections', 'subsectionData is empty!');
        return;
    end

    % Optional Mw filter
    if isfinite(minMw) && ismember('Mw', All_Final_Ruptures.Properties.VariableNames)
        keepMask = All_Final_Ruptures.Mw >= minMw;
        All_Final_Ruptures = All_Final_Ruptures(keepMask, :);
    end

    total = height(All_Final_Ruptures);
    if total == 0
        warning('save_all_ruptures_SD_Batched:EmptyAfterFilter', 'No ruptures match the filter criteria.');
        return;
    end

    if isfinite(maxRuptures) && total > maxRuptures
        fprintf('ℹ️ Capping ruptures from %d to %d (MaxRuptures).\n', total, maxRuptures);
        All_Final_Ruptures = All_Final_Ruptures(1:maxRuptures, :);
        total = height(All_Final_Ruptures);
    end

    plots_per_fig = 12; % 3x4 grid
    num_figs      = ceil(total / plots_per_fig);

    % Rough empirical estimate (~0.6 s per figure at 150 dpi)
    estMinutes = (num_figs * 0.6) / 60;

    if total > warnCount
        warning('save_all_ruptures_SD_Batched:LargeBatch', ...
            '%d ruptures -> %d PNG files (~%.1f min). Consider filtering (e.g. active ruptures only or ''MinMw'', X).', ...
            total, num_figs, estMinutes);

       mwTol = 0.5; % +/- 0.5 around target Mw when a single number is entered

    if estMinutes >= 1
        promptMsg = sprintf(['Proceed with %d PNG files [y], enter target Mw (e.g. 6.5 for %.1f' char(177) '%.1f), ' ...
                             'or [N] to abort: '], num_figs, 6.5, mwTol);
        resp = strtrim(input(promptMsg, 's'));

        % Support "6.5 +- 0.2" / "6.5 +/- 0.2" or "6.0-7.0"
        tokRange = regexp(resp, '^\s*([0-9]+(?:\.[0-9]+)?)\s*(?:\+/-|\+-|\xB1)\s*([0-9]+(?:\.[0-9]+)?)\s*$', 'tokens', 'once');
        tokSpan  = regexp(resp, '^\s*([0-9]+(?:\.[0-9]+)?)\s*-\s*([0-9]+(?:\.[0-9]+)?)\s*$', 'tokens', 'once');
        mwSingle = str2double(resp);

        if ~isempty(tokRange)
            mwCenter = str2double(tokRange{1});
            tolVal   = str2double(tokRange{2});
            loMw = mwCenter - tolVal;
            hiMw = mwCenter + tolVal;
            filterDesc = sprintf('%.2f +/- %.2f', mwCenter, tolVal);
            hasMwFilter = true;
        elseif ~isempty(tokSpan)
            loMw = str2double(tokSpan{1});
            hiMw = str2double(tokSpan{2});
            if loMw > hiMw, tmp = loMw; loMw = hiMw; hiMw = tmp; end
            filterDesc = sprintf('[%.2f, %.2f]', loMw, hiMw);
            hasMwFilter = true;
        elseif isfinite(mwSingle)
            loMw = mwSingle - mwTol;
            hiMw = mwSingle + mwTol;
            filterDesc = sprintf('%.2f +/- %.2f', mwSingle, mwTol);
            hasMwFilter = true;
        else
            hasMwFilter = false;
        end

        if hasMwFilter
            if ~ismember('Mw', All_Final_Ruptures.Properties.VariableNames)
                warning('save_all_ruptures_SD_Batched:MissingMw', 'Mw column not found; ignoring Mw filter.');
            else
                keepMask = (All_Final_Ruptures.Mw >= loMw) & (All_Final_Ruptures.Mw <= hiMw);
                All_Final_Ruptures = All_Final_Ruptures(keepMask, :);
                total = height(All_Final_Ruptures);
                if total == 0
                    fprintf('⏹️ No ruptures in Mw range %s. Aborted.\n', filterDesc);
                    return;
                end
                num_figs = ceil(total / plots_per_fig);
                fprintf('ℹ️ Filtered to %d ruptures (Mw %s) -> %d PNG files.\n', total, filterDesc, num_figs);
            end
        elseif ~strcmpi(resp, 'y')
            fprintf('⏹️ Aborted batch export.\n');
            return;
        end
    end

    output_dir = './Output/Ruptures';
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end

    fprintf('💾 Saving %d batches (12 ruptures each) in %s...\n', num_figs, output_dir);

    for f = 1:num_figs
        hFig = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [100 100 1600 1200]);

        start_idx = (f - 1) * plots_per_fig + 1;
        end_idx   = min(f * plots_per_fig, total);

        for i = start_idx:end_idx
            ax_idx = mod(i - 1, plots_per_fig) + 1;
            subplot(3, 4, ax_idx);
            plot_rupture_SD_view(All_Final_Ruptures(i, :), subsectionData);
        end

        drawnow;

        if ismember('Rupture_ID', All_Final_Ruptures.Properties.VariableNames)
            id_start = All_Final_Ruptures.Rupture_ID(start_idx);
            id_end   = All_Final_Ruptures.Rupture_ID(end_idx);
        else
            id_start = start_idx;
            id_end   = end_idx;
        end

        filename  = sprintf('Batch_Rup%d_to_Rup%d.png', id_start, id_end);
        full_path = fullfile(output_dir, filename);

        exportgraphics(hFig, full_path, 'Resolution', 150);
        close(hFig);

        fprintf('   ...saved batch %d/%d (%s)\n', f, num_figs, filename);
    end

    fprintf('✅ Done.\n');
    end

%% ================== HELPER FUNCTION ==================
function plot_rupture_SD_view(rupture_row, Global_Subsections_Data)
    hold on; box on;

    rupture_IDs = rupture_row.Global_IDs{1};
    isActiveSub = ismember(Global_Subsections_Data.Global_ID, rupture_IDs);
    Rup_Sub     = Global_Subsections_Data(isActiveSub, :);

    if isempty(Rup_Sub)
        title(sprintf('Rup %d | Mw %.2f (no match)', rupture_row.Rupture_ID, rupture_row.Mw), 'FontSize', 9);
        set(gca, 'FontSize', 7, 'XTick', [], 'YTick', []);
        return;
    end

    faults_involved = unique(Rup_Sub.Fault_ID);

    color_active = [0.85 0.33 0.1]; % orange
    color_bg     = [0.92 0.92 0.92]; % light grey

    current_x_offset = 0;

    for k = 1:numel(faults_involved)
        f_id = faults_involved(k);
        fMask = (Global_Subsections_Data.Fault_ID == f_id);
        f_data = Global_Subsections_Data(fMask, :);

        scatter(f_data.S_idx + current_x_offset, -f_data.D_idx, 25, ...
            'MarkerFaceColor', color_bg, 'MarkerEdgeColor', [0.8 0.8 0.8], 'LineWidth', 0.3);

        active_in_f = f_data(isActiveSub(fMask), :);
        if ~isempty(active_in_f)
            scatter(active_in_f.S_idx + current_x_offset, -active_in_f.D_idx, 30, ...
                'MarkerFaceColor', color_active, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
        end

        text(mean(f_data.S_idx) + current_x_offset, 0.5, sprintf('F%d', f_id), ...
            'HorizontalAlignment', 'center', 'FontSize', 7, 'FontWeight', 'bold');

        current_x_offset = current_x_offset + max(f_data.S_idx) + 2;
    end

    title(sprintf('Rup %d | Mw %.2f', rupture_row.Rupture_ID, rupture_row.Mw), 'FontSize', 9);
    set(gca, 'FontSize', 7, 'XTick', [], 'YTick', []);
    axis tight;
    yl = ylim;
    ylim([yl(1) - 0.5, 1.5]);
end
end
