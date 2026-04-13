function [background_est, sigma_b, sigma_n] = LevesqueBackground(image, window_sizes, update_threshold, plotFlag)
% LevesqueBackground Estimates background using Levesque's Method of local
% averages.
%   Applies computer vision techniques to speed up averaging over local
%   points. Applies image cumulative sum and indexes into cumulative image
%   to calculate averages.
%
%   Inputs: image            - matrix of pixel intensities
%           window_sizes     - scalar or array of window sizes to apply averages
%           update_threshold - stop condition; iterate until avg update is below this
%           plotFlag         - flag to generate plots
% 
%   Outputs: background_est - estimated background image, same size as image
%            sigma_b        - standard deviation of the background image
%            sigma_n        - estimated non-background noise

    fprintf("\n---- Starting Levesque Method of Background Estimation ----\n\n")

    [rows, cols] = size(image);
    background_est = zeros(rows, cols);
    counter   = 0;
    k         = 3;
    avg_update = Inf;

    % Remove saturated pixels using a scalar max (consistent with PSF fix)
    image_nonSat = image;
    image_nonSat(image_nonSat >= max(image(:))) = NaN;

    % Create binary mask for valid (non-saturated) pixels
    valid_mask = ~isnan(image_nonSat);
    integral_count_base = cumsum(cumsum(double(valid_mask), 1), 2);
    integral_count = zeros(rows + 1, cols + 1);
    integral_count(2:end, 2:end) = integral_count_base;

    index_cache = containers.Map('KeyType', 'int32', 'ValueType', 'any');

    [I, J] = ndgrid(1:rows, 1:cols);   % pixel coordinate grids (static)

    while avg_update > update_threshold || counter < length(window_sizes)

        window_size = window_sizes(mod(counter, length(window_sizes)) + 1);

        % Build or retrieve cached index arrays for this window_size
        cache_key = int32(window_size);
        if ~isKey(index_cache, cache_key)
            r_min = max(1,    I - window_size);
            r_max = min(rows, I + window_size);
            c_min = max(1,    J - window_size);
            c_max = min(cols, J + window_size);

            % Pre-compute flat indices into the padded integral image.
            % +1 offsets account for the zero-padding row/column added above.
            pad_rows = rows + 1;
            pad_cols = cols + 1;
            % idx_11 = (c_max    ) * pad_rows + r_max;      % (r_max+1, c_max+1) in 1-based padded
            % idx_10 = (c_max    ) * pad_rows + r_min - 1;  % (r_min,   c_max+1)
            % idx_01 = (c_min - 1) * pad_rows + r_max;      % (r_max+1, c_min  )
            % idx_00 = (c_min - 1) * pad_rows + r_min - 1;  % (r_min,   c_min  )
            idx_11 = sub2ind(size(integral_count), r_max + 1, c_max + 1);
            idx_10 = sub2ind(size(integral_count), r_min, c_max + 1);
            idx_01 = sub2ind(size(integral_count), r_max + 1, c_min);
            idx_00 = sub2ind(size(integral_count), r_min, c_min);


            index_cache(cache_key) = struct( ...
                'idx_11', idx_11, 'idx_10', idx_10, ...
                'idx_01', idx_01, 'idx_00', idx_00);
        end
        cached = index_cache(cache_key);

        % Background-subtract and threshold
        image_back_sub = image - background_est;

        med_image   = median(image_back_sub(:), 'omitmissing');
        sigma_image = std(image_back_sub(:),    'omitmissing');
        threshold   = med_image + k * sigma_image;

        background_mask = image_back_sub < threshold;

        % Zero out non-background pixels before integral image computation
        image_filled = image_back_sub;
        image_filled(~background_mask) = 0;

        % Compute integral image of background-only pixels
        integral_img_base = cumsum(cumsum(image_filled, 1), 2);

        % Manual zero-padding (see OPTIMIZATION 3)
        integral_img = zeros(rows + 1, cols + 1);
        integral_img(2:end, 2:end) = integral_img_base;

        % Vectorized window sum and count via integral image lookups
        window_sum   = integral_img(cached.idx_11)   - integral_img(cached.idx_10) ...
                     - integral_img(cached.idx_01)   + integral_img(cached.idx_00);

        window_count = integral_count(cached.idx_11) - integral_count(cached.idx_10) ...
                     - integral_count(cached.idx_01) + integral_count(cached.idx_00);

        % Compute local mean; guard against empty windows
        local_mean = window_sum ./ max(window_count, 1);
        local_mean(window_count == 0) = 0;

        % Accumulate background estimate
        background_est = background_est + local_mean;

        counter    = counter + 1;
        avg_update = mean(local_mean(:));

        fprintf("Average Update with Levesque iteration %d: %f\n", counter, avg_update)
    end

    % Final background-subtracted image and noise statistics
    image_back_sub = image - background_est;
    sigma_b = std(background_est(:));

    final_threshold  = median(image_back_sub(:), 'omitmissing') ...
                     + k * std(image_back_sub(:), 'omitmissing');
    background_mask_final = image_back_sub < final_threshold;
    sigma_n = std(image_back_sub(background_mask_final));

    if plotFlag
        figure()
        imagesc(background_est)
        colorbar;
        colormap("gray")
        title("Background Estimation")
    end

    fprintf("\n---- Total of %d iterations of Levesque Method ----\n", counter)
end