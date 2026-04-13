function [sigma_PSF] = PSF_Estimate(image_double, plotFlag)
% PSF_Estimate Estimates the Point Spread Function based on regions assumed
% to be signal.
%   Applies connected clustering and takes the average of cluster height and
%   width to estimate the PSF.
%
%   Inputs: 
%       image_raw   - image left in raw intensity data type
%       plotFlag    - flag to plot image, set true to plot
% 
%   Outputs: 
%       sigma_PSF  - estimated point spread function 

    % Set as general constants
    k = 3;    
    PSF_lower_bound = 3;

    % Convert and isolate non-saturated pixels
    image_nonSat = image_double;
    image_nonSat(image_nonSat >= (0.95*max(image_double(:)))) = NaN;
    
    % Find statistics for threshold
    avg_image = median(image_nonSat(:), 'omitmissing');
    sigma_image = std(image_nonSat(:), 'omitmissing');
    
    % Create mask of signal
    threshold = avg_image + k * sigma_image;
    mask = image_double > threshold;

    if plotFlag
        figure()
        imagesc(mask)
        colorbar;
        colormap("gray")
        title_text = sprintf("Non-Saturated Pixels Above %g", threshold);
        title(title_text);
    end

    % After you have your binary mask
    CC = bwconncomp(mask);  % Find connected components
    % Get properties of each cluster
    stats = regionprops(CC, 'Area', 'Centroid', 'BoundingBox');

    if plotFlag
        labeledImage  = labelmatrix(CC);
        coloredLabels = label2rgb(labeledImage, 'jet', 'k', 'shuffle');
        figure()
        imshow(coloredLabels);
        title("Connected Clustering Image")
    end
    
    
    if CC.NumObjects == 0
        error("PSF could not be estimated")
    end
 
    bboxes  = reshape([stats.BoundingBox], 4, []);  % rows: [x; y; w; h]
    widths  = bboxes(3, :);                          % bounding-box widths
    heights = bboxes(4, :);                          % bounding-box heights
 
    % Keep only clusters wider than PSF_lower_bound
    valid = widths > PSF_lower_bound;
    widths  = widths(valid);
    heights = heights(valid);
 
    avg_width  = median(widths);
    avg_height = median(heights);
 
    % Assume larger PSF from height vs. width; apply Airy Disk approximation
    % (3 * sigma_PSF ≈ radius of Airy disk)
    PSF_est = max(avg_width, avg_height) / 3;
 
    if isnan(PSF_est)
        error("PSF could not be estimated")
    end
 
    fprintf("Estimated PSF Size: %f pixels\n\n", PSF_est)
    sigma_PSF = PSF_est;
end