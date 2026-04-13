clear; close all; clc;

plot_Images = true;

%% File Intake
filename = "C:\Users\cpark\Downloads\ISS_MexicoToBrunswick\ISS030-E-58862.jpg";

[image_color, image_raw, image_double] = Image_Read(filename, plot_Images);

imgSize = size(image_double);

[cx, cy, r, inlierPts] = detectLimb(image_raw, 'Threshold', [0.01 0.04]);

figure(2)
hold on;
% Draw inlier edge points
plot(inlierPts(:,1), inlierPts(:,2), 'y.', 'MarkerSize', 4);
 
% Draw fitted circle arc (only over image extent)
theta = linspace(0, 2*pi, 1000);
xArc  = cx + r*cos(theta);
yArc  = cy + r*sin(theta);
inImg = xArc >= 1 & xArc <= imgSize(2) & yArc >= 1 & yArc <= imgSize(1);
plot(xArc(inImg), yArc(inImg), 'r-', 'LineWidth', 2.5);
 
legend('Inlier edges','Fitted limb','True limb', ...
       'Location','southeast','TextColor','w');
 

function [cx, cy, r, inlierPts] = detectLimb(img, varargin)
% DETECTLIMB  Lightweight partial Earth limb detector
%   [cx, cy, r] = detectLimb(img)
%   [cx, cy, r] = detectLimb(img, 'Threshold', [0.05 0.15], ...
%                                  'PixelTol',   2.0,        ...
%                                  'MaxIter',    500,        ...
%                                  'MinInliers', 20)

    % --- Parse options ---
    p = inputParser;
    addParameter(p, 'Threshold',  [0.05 0.15]);
    addParameter(p, 'PixelTol',   2.0);
    addParameter(p, 'MaxIter',    500);
    addParameter(p, 'MinInliers', 20);
    parse(p, varargin{:});
    tol        = p.Results.PixelTol;
    maxIter    = p.Results.MaxIter;
    minInliers = p.Results.MinInliers;

    % --- Step 1: Edge detection ---
    if size(img,3) == 3
        gray = rgb2gray(img);
    else
        gray = img;
    end
    edges = edge(gray, 'Canny', p.Results.Threshold);

    % --- Step 2: Get edge coordinates (Nx2, single precision) ---
    [row, col] = find(edges);
    pts = single([col, row]);                  % single = half the memory of double
    N   = size(pts, 1);

    if N < minInliers
        error('Too few edge points (%d) to fit limb', N);
    end

    % --- Step 3: RANSAC circle fit ---
    bestScore  = 0;
    bestParams = [0 0 1];

    for iter = 1:maxIter
        % Sample 3 random points
        idx = randperm(N, 3);
        p3  = pts(idx, :);

        % Fit circle to 3 points (closed form, no matrix solve)
        params = circleFrom3Pts(p3);
        if isempty(params), continue; end

        % Score: count inliers
        dx = pts(:,1) - params(1);
        dy = pts(:,2) - params(2);
        dist = abs(sqrt(dx.*dx + dy.*dy) - params(3));
        score = sum(dist < tol);

        if score > bestScore
            bestScore  = score;
            bestParams = params;
        end

        % Early exit if enough inliers found
        if score > 0.8 * N, break; end
    end

    % --- Step 4: Refit on all inliers for accuracy ---
    dx       = pts(:,1) - bestParams(1);
    dy       = pts(:,2) - bestParams(2);
    inlierMask = abs(sqrt(dx.*dx + dy.*dy) - bestParams(3)) < tol;
    inlierPts  = pts(inlierMask, :);

    [cx, cy, r] = fitCircleLSQ(double(inlierPts));
end


function params = circleFrom3Pts(p)
% Closed-form circle through 3 points — no toolbox, minimal ops
    ax = p(1,1); ay = p(1,2);
    bx = p(2,1); by = p(2,2);
    cx = p(3,1); cy = p(3,2);

    D = 2*(ax*(by-cy) + bx*(cy-ay) + cx*(ay-by));
    if abs(D) < 1e-6, params = []; return; end  % collinear

    ux = ((ax^2+ay^2)*(by-cy) + (bx^2+by^2)*(cy-ay) + (cx^2+cy^2)*(ay-by)) / D;
    uy = ((ax^2+ay^2)*(cx-bx) + (bx^2+by^2)*(ax-cx) + (cx^2+cy^2)*(bx-ax)) / D;
    r  = sqrt((ax-ux)^2 + (ay-uy)^2);

    params = [ux, uy, r];
end


function [cx, cy, r] = fitCircleLSQ(pts)
% Kasa least squares circle fit — solves a 3x3 system, very fast
    x = pts(:,1);  y = pts(:,2);
    A = [2*x, 2*y, ones(size(x))];
    b = x.^2 + y.^2;
    params = A \ b;
    cx = params(1);
    cy = params(2);
    r  = sqrt(params(3) + cx^2 + cy^2);
end