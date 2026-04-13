function Plot_Tracks(fig, frameIdx, confirmedTracks, tentativeTracks, image_color)
% Plot_Tracks Renders a tracking overlay on the current frame image.
%   Draws tentative tracks as dim squares, confirmed tracks as colored
%   circles with velocity arrows, covariance ellipses, and ID labels.
%   Updates the figure in-place each frame for live display.
%
%   Inputs: fig             - figure handle to draw into
%           frameIdx        - current frame number (for title)
%           confirmedTracks - array of confirmed track structs from trackerTOMHT
%           tentativeTracks - array of tentative track structs from trackerTOMHT
%           image_color     - RGB image for the current frame

    figure(fig)
    imshow(image_color)
    hold("on")

    if numel(tentativeTracks) > 0
        tent_states = horzcat(tentativeTracks.State)';   % [N x 4] matrix
        plot(tent_states(:,1), tent_states(:,2), 's', ...
            'Color',      [0.5 0.5 1], ...
            'MarkerSize',  8, ...
            'LineWidth',   1.5);
    end

    vscale = 5;   % velocity arrow scale factor — tune to your image units
 
    % Colormap for confirmed tracks — one stable color per track ID.
    n_confirmed = numel(confirmedTracks);
    colors = lines(max(1, n_confirmed));
 
    for k = 1:n_confirmed
        state    = confirmedTracks(k).State;
        stateCov = confirmedTracks(k).StateCovariance;
        trackID  = confirmedTracks(k).TrackID;
        c        = colors(mod(trackID-1, size(colors,1)) + 1, :);
 
        % Track position marker
        plot(state(1), state(2), 'o', ...
            'Color',          c, ...
            'MarkerSize',      10, ...
            'LineWidth',       2.0, ...
            'MarkerFaceColor', c);
 
        % Velocity arrow
        quiver(state(1), state(2), state(3)*vscale, state(4)*vscale, 0, ...
            'Color',       c, ...
            'LineWidth',   2.0, ...
            'MaxHeadSize', 0.5);
 
        % 2-sigma uncertainty ellipse from position block of covariance
        P_pos = stateCov(1:2, 1:2);
        drawCovEllipse(fig, state(1:2), P_pos, 3, c);
 
        % Track ID label
        text(state(1)+6, state(2)-6, sprintf('T%d', trackID), ...
            'Color',      c, ...
            'FontSize',   10, ...
            'FontWeight', 'bold');
    end
 
    % --- Legend ---
    h    = gobjects(3, 1);
    h(1) = plot(nan, nan, 'w+', 'MarkerSize', 8,  'LineWidth', 1.5);
    h(2) = plot(nan, nan, 's',  'Color', [0.5 0.5 1], 'MarkerSize', 8, 'LineWidth', 1.5);
    h(3) = plot(nan, nan, 'o',  'Color', 'y', 'MarkerSize', 10, 'MarkerFaceColor', 'y');
 
    legend(h, 'Detection', 'Tentative', 'Confirmed', ...
        'TextColor', 'w', ...
        'Color',     [0.15 0.15 0.15], ...
        'Location',  'northwest');
 
    title(sprintf('Frame %d  |  Confirmed: %d  Tentative: %d', ...
        frameIdx, numel(confirmedTracks), numel(tentativeTracks)));
 
    drawnow;
end