function Plot_Timings(timings, stepNames)
% Plot_Timings  Produces a three-panel timing analysis figure.
%   Generates and saves a timing breakdown figure with:
%     Panel 1 — Stacked area chart: per-frame total time, coloured by step
%     Panel 2 — Per-step time series: individual step cost across frames
%     Panel 3 — Mean time bar chart: average cost per step with std error bars
%
%   Inputs: timings   = [nFrames x nSteps] matrix of step times in seconds
%           stepNames = cell array of step name strings, length nSteps

    [nFrames, nSteps] = size(timings);
    frameIdxs  = 1:nFrames;
    meanTimes  = mean(timings, 1);
    stdTimes   = std(timings, 0, 1);
    totalPerFrame = sum(timings, 2);

    % Print summary table to console
    fprintf("\n======== Timing Summary (seconds) ========\n")
    fprintf("%-20s  %8s  %8s  %8s  %8s\n", "Step", "Mean", "Std", "Min", "Max")
    fprintf("%s\n", repmat('-', 1, 60))
    for s = 1:nSteps
        fprintf("%-20s  %8.4f  %8.4f  %8.4f  %8.4f\n", ...
            stepNames{s}, meanTimes(s), stdTimes(s), ...
            min(timings(:,s)), max(timings(:,s)))
    end
    fprintf("%s\n", repmat('-', 1, 60))
    fprintf("%-20s  %8.4f  %8.4f  %8.4f  %8.4f\n", ...
        "Total", mean(totalPerFrame), std(totalPerFrame), ...
        min(totalPerFrame), max(totalPerFrame))
    fprintf("==========================================\n\n")

    % Color palette: one distinct color per step
    colors = lines(nSteps);

    fig = figure('Name', 'Pipeline Timing Analysis', ...
                 'Position', [100, 100, 1200, 900]);

    % ------------------------------------------------------------------ %
    %  Panel 1 — Stacked area: total frame time broken down by step
    % ------------------------------------------------------------------ %
    ax1 = subplot(3, 1, 1);
    areaH = area(frameIdxs, timings);
    for s = 1:nSteps
        areaH(s).FaceColor = colors(s,:);
        areaH(s).FaceAlpha = 0.85;
        areaH(s).EdgeColor = 'none';
    end
    hold on
    % Overlay total frame time as a thin line so spikes are visible
    plot(frameIdxs, totalPerFrame, 'k-', 'LineWidth', 1, 'DisplayName', 'Total')
    hold off
    xlabel('Frame')
    ylabel('Time (s)')
    title('Per-Frame Pipeline Time — Stacked by Step')
    legend(stepNames, 'Location', 'northwest', 'FontSize', 8)
    grid on
    xlim([1 nFrames])

    % ------------------------------------------------------------------ %
    %  Panel 2 — Per-step time series: spot which step varies most
    % ------------------------------------------------------------------ %
    ax2 = subplot(3, 1, 2);
    hold on
    lineH = gobjects(nSteps, 1);
    for s = 1:nSteps
        lineH(s) = plot(frameIdxs, timings(:,s), ...
            'Color',     colors(s,:), ...
            'LineWidth', 1.2, ...
            'DisplayName', stepNames{s});
    end
    hold off
    xlabel('Frame')
    ylabel('Time (s)')
    title('Per-Step Time Series')
    legend(lineH, 'Location', 'northeast', 'FontSize', 8)
    grid on
    xlim([1 nFrames])

    % ------------------------------------------------------------------ %
    %  Panel 3 — Mean bar chart with std error bars
    % ------------------------------------------------------------------ %
    ax3 = subplot(3, 1, 3);
    barH = bar(meanTimes, 'FaceColor', 'flat');
    for s = 1:nSteps
        barH.CData(s,:) = colors(s,:);
    end
    hold on
    errorbar(1:nSteps, meanTimes, stdTimes, ...
        'k.', 'LineWidth', 1.2, 'CapSize', 6)
    hold off
    set(ax3, 'XTick', 1:nSteps, 'XTickLabel', stepNames, ...
             'XTickLabelRotation', 25)
    ylabel('Mean Time (s)')
    title('Mean Step Time  ±  1 Std Dev')
    grid on

    % Annotate each bar with its percentage of total mean time
    totalMean = sum(meanTimes);
    for s = 1:nSteps
        pct = 100 * meanTimes(s) / totalMean;
        text(s, meanTimes(s) + stdTimes(s) + 0.002*max(meanTimes), ...
            sprintf('%.1f%%', pct), ...
            'HorizontalAlignment', 'center', ...
            'FontSize', 8)
    end

    sgtitle(sprintf('Timing Analysis  —  %d Frames  |  Mean Total: %.3f s/frame  (%.1f FPS)', ...
        nFrames, mean(totalPerFrame), 1/mean(totalPerFrame)), ...
        'FontSize', 12, 'FontWeight', 'bold')

    % Link x-axes of the two time-series panels so zoom/pan stays in sync
    linkaxes([ax1, ax2], 'x')

    % Save figure
    saveas(fig, 'timing_analysis.png')
    fprintf("Timing figure saved to timing_analysis.png\n")
end