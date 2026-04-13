clear; close all; clc;

plot_Images = false;

%% File Intake
folderPath = "C:\Users\cpark\ASEN 6084\Final Project\ISS_MexicoToBrunswick";
files = [dir(fullfile(folderPath, '*.jpg')); ...
         dir(fullfile(folderPath, '*.png')); ...
         dir(fullfile(folderPath, '*.bmp'))];

nFrames = length(files);

%% System Parameters
dt = 1;
% Note: timestamps has nFrames+1 elements (0..nFrames). Frame k uses
% timestamps(k), so frame 1 -> t=0, frame 2 -> t=1, etc.
timestamps = 0:nFrames * dt;

% MATLAB's built-in TOMHT Tracker
tracker = trackerTOMHT( ...
    'FilterInitializationFcn', @AWGN_Accel_EKF, ...
    'MaxNumTracks',            200, ...
    'MaxNumDetections',        100,  ...
    'MaxNumSensors',           1,   ...
    'MaxNumTrackBranches',     3);
track_fig = figure();

%% GIF Setup
gifPath    = 'tracker_output.gif';
gifDelay   = 0.1;
firstFrame = true;

%% Timing Setup
% Pre-allocate one row per frame for each pipeline step.
% Columns: [ImageRead, PSF, Background, MatchFilter, Measurements, Tracker, Plot, GIF]
stepNames = {'Image Read', 'PSF Estimate', 'Background', ...
             'Match Filter', 'Measurements', 'Tracker', 'Plot', 'GIF'};
nSteps    = numel(stepNames);
timings   = zeros(nFrames, nSteps);   % seconds

%% Main Processing Loop
for frameIdx = 1:nFrames

    clf(track_fig)

    % ------------------------------------------------------------------ %
    %  Step 1 — Image Read
    % ------------------------------------------------------------------ %
    tic
    fileName = files(frameIdx).name;
    filePath = files(frameIdx).folder;
    filename = string(fullfile(filePath, fileName));
    [image_color, image_double] = Image_Read(filename, plot_Images);
    timings(frameIdx, 1) = toc;

    % ------------------------------------------------------------------ %
    %  Step 2 — PSF Estimation
    % ------------------------------------------------------------------ %
    tic
    sigma_PSF = PSF_Estimate(image_double, plot_Images);
    timings(frameIdx, 2) = toc;

    % ------------------------------------------------------------------ %
    %  Step 3 — Levesque Background Estimation
    % ------------------------------------------------------------------ %
    tic
    epsilon      = 0.01;
    window_large = floor(20 * 6 * sigma_PSF);
    window_small = floor(10 * 6 * sigma_PSF);
    window_sizes = [window_large, window_small];
    [background_est, ~, sigma_n] = LevesqueBackground(image_double, window_sizes, epsilon, plot_Images);
    timings(frameIdx, 3) = toc;

    % ------------------------------------------------------------------ %
    %  Background subtraction (not timed separately — trivial arithmetic)
    % ------------------------------------------------------------------ %
    image_b = image_double - background_est;

    if plot_Images
        figure(); imagesc(image_b); colorbar; colormap("gray")
        title("Background Subtracted Image")
    end

    % ------------------------------------------------------------------ %
    %  Step 4 — Match Filter
    % ------------------------------------------------------------------ %
    tic
    [MF_image, sigma_MF] = MatchFilter(image_b, sigma_PSF, sigma_n);
    timings(frameIdx, 4) = toc;

    if plot_Images
        figure(); imagesc(MF_image); colorbar; colormap("gray")
        title("Match Filter Score Image")
    end

    % ------------------------------------------------------------------ %
    %  Step 5 — Object Detection / Measurements
    % ------------------------------------------------------------------ %
    tic
    p_FA = 1e-5;
    T_NP = sigma_MF * NeymanPearsonThresh(p_FA) + 1500;
    [centroid_ests, centroid_covs, SNR_ests] = Image_Measurements( ...
        MF_image, T_NP, image_b, 100, sigma_PSF, sigma_n, plot_Images);
    timings(frameIdx, 5) = toc;

    % ------------------------------------------------------------------ %
    %  Step 6 — TOMHT Tracker
    % ------------------------------------------------------------------ %
    tic
    t  = timestamps(frameIdx);
    N  = numel(centroid_ests);
    detections = cell(N, 1);
    for i = 1:N
        detections{i} = objectDetection(t, ...
            centroid_ests{i}(:), ...
            'MeasurementNoise', centroid_covs{i});
    end
    [confirmedTracks, tentativeTracks, ~] = tracker(detections, t);
    timings(frameIdx, 6) = toc;

    % ------------------------------------------------------------------ %
    %  Step 7 — Plot Tracks
    % ------------------------------------------------------------------ %
    tic
    Plot_Tracks(track_fig, frameIdx, confirmedTracks, tentativeTracks, image_color)
    timings(frameIdx, 7) = toc;

    % ------------------------------------------------------------------ %
    %  Step 8 — GIF Capture
    % ------------------------------------------------------------------ %
    tic
    frame              = getframe(gcf);
    imData             = frame2im(frame);
    [indImg, cmap]     = rgb2ind(imData, 256);
    if firstFrame
        imwrite(indImg, cmap, gifPath, 'gif', 'Loopcount', Inf, 'DelayTime', gifDelay);
        firstFrame = false;
    else
        imwrite(indImg, cmap, gifPath, 'gif', 'WriteMode', 'append', 'DelayTime', gifDelay);
    end
    timings(frameIdx, 8) = toc;

end

%% Timing Analysis
Plot_Timings(timings, stepNames);