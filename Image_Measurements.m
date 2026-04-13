function [centroid_ests, centroid_covs, SNR_ests] = Image_Measurements(image_MF, threshold, image_background, SNR_threshold, sigma_PSF, sigma_n, plotFlag)
% Image_Measurements extracts measurements and uncertainties from an image.
%   Extracts measurements from a Match Filter image and a threshold (ideally
%   from Neyman-Pearson). Signal crop images are extracted and statistics
%   are calculated for each detected cluster.
%
%   Inputs: 
%       image_MF         - match filter image
%       threshold        - threshold to determine signal pixels
%       image_background - background subtracted image
%       SNR_threshold    - Threshold to declare a measurement as detection
%       sigma_PSF        - point spread function 
%       sigma_n          - read noise
% 
%   Outputs: 
%       centroid_ests    - Subpixel centroid for each signal
%       centroid_covs    - centroid covariances for each signal
%       SNR_ests         - Estimated Signal to Noise Ratio for each signal

    fprintf("\n---- Starting Image Measurements ----\n\n")
    fprintf("Using SNR Threshold: %g\n", SNR_threshold)

    % Calc window for crop image
    half_window = ceil(3 * sigma_PSF);

    % Extract Signal pixels
    detect_map = image_MF > threshold;

    % IMPORTANT: Only cluster non-zero pixels
    masked_image = image_MF .* (detect_map);
    
    % Apply connected clustering to get intensity weighted centroid
    CC = bwconncomp(detect_map);

    if plotFlag
        labeledImage  = labelmatrix(CC);
        coloredLabels = label2rgb(labeledImage, 'jet', 'k', 'shuffle');
        figure()
        imshow(coloredLabels);
        title("Measurement Clusters")
    end
                        
    % Extract weighted centroid and basic properties from each region
    % 'WeightedCentroid' computes the intensity-weighted center of mass
    %  using masked_MF as the grayscale weight image
    % Can add 'MaxIntensity', 'MeanIntensity', 'Centroid'
    props = regionprops(CC, masked_image, ...
        'WeightedCentroid', ...   % Intensity-weighted centroid (main output)
        'Area');               % Number of pixels in region
    

    n_props = numel(props);
    centroid_ests = cell(1, n_props);
    centroid_covs = cell(1, n_props);
    SNR_ests      = cell(1, n_props);
    n_detections  = 0;

    if isempty(props)
        warning('No valid clusters found after area filtering.');
    else
        % Stack weighted centroids into the same format as before [row, col]
        % Note: regionprops returns [col, row] (x,y) so we flip to [row, col]
        fprintf('regionprops: %d regions found after noise filtering\n', numel(props));
        weighted_centroids = vertcat(props.WeightedCentroid);
        centroid_coarse = round(weighted_centroids);

        % sortedProps = sortrows([areas, centroid_coarse], 1, "descend");
        % areas = sortedProps(:,1);
        % centroid_coarse = sortedProps(:,2:3);
        % areas = areas(1:10);
        % centroid_coarse = centroid_coarse(1:10,:);

        n_regions = size(centroid_coarse, 1);

        [img_rows, img_cols] = size(image_background);
 
        for i = 1:n_regions
            r1 = max(1,        centroid_coarse(i,2) - half_window);
            r2 = min(img_rows, centroid_coarse(i,2) + half_window);
            c1 = max(1,        centroid_coarse(i,1) - half_window);
            c2 = min(img_cols, centroid_coarse(i,1) + half_window);
 
            crop_img = image_background(r1:r2, c1:c2);
 
            [sub_centroid, sigma_c, ~, ~, SNR] = Image_Stats(crop_img, 0, sigma_n);
 
            if SNR > SNR_threshold
                n_detections = n_detections + 1;
                centroid_ests{n_detections} = centroid_coarse(i,:) + sub_centroid;
                centroid_covs{n_detections} = diag(sigma_c.^2);
                SNR_ests{n_detections}      = SNR;
            end
        end
    end

    % Trim pre-allocated arrays to the number of actual detections
    centroid_ests = centroid_ests(1:n_detections);
    centroid_covs = centroid_covs(1:n_detections);
    SNR_ests      = SNR_ests(1:n_detections);

    fprintf("Number of Successful Detections: %d\n", length(centroid_ests))
    fprintf("\n---- Image Measurements Done ----\n\n")
end