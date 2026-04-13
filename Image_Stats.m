function [centroid, sigma_c, sigma_s, S, SNR] = Image_Stats(image, background, sigma_AWGN)
% Image_Stats Computes subpixel centroid, uncertainty, and SNR for a crop image.
%
%   Inputs:
%       image      - 2D matrix of pixel intensities (photon counts) for one detection
%       background - Background level to subtract; pass 0 if already subtracted
%       sigma_AWGN - Read noise standard deviation (sigma_n)
%
%   Outputs:
%       centroid  - [x_c, y_c] subpixel centroid offset from crop centre (pixels)
%       sigma_c   - [sigma_c_x, sigma_c_y] centroid uncertainty (pixels)
%       sigma_s   - Photometric (flux) uncertainty
%       S         - Total integrated flux (sum of pixel values)
%       SNR       - Signal-to-noise ratio estimate


    [num_rows, num_cols] = size(image);
    m = num_rows * num_cols;    
    [X, Y] = meshgrid((1:num_cols) - ceil(num_cols/2), ...
                      (1:num_rows) - ceil(num_rows/2));

    Xv = X(:);
    Yv = Y(:);
    img_v = image(:);

    S = sum(image(:));
    backgound_sub_img = image - background;

    x_c = sum(Xv .* img_v) / S;
    y_c = sum(Yv .* img_v) / S;
    centroid = [x_c, y_c];

    % Compute centroid uncertainty
    sHat = sum(backgound_sub_img(:));
    sigma_sqr = sigma_AWGN^2;
 
    % Multiplicative noise term (shared factor for additive noise terms)
    sigma1_sqr = m * sigma_sqr / (S^2 + m * sigma_sqr);
    sum_X2 = sum(Xv.^2);
    sum_Y2 = sum(Yv.^2);

    % Additive noise contribution to centroid uncertainty
    sigma2_x_sqr = sigma1_sqr * sum_X2;
    sigma2_y_sqr = sigma1_sqr * sum_Y2;

    % Discretization noise
    if (num_rows/2) > 10
        % PSF is large
        % Assume uniform
        sigma3_sqr = 1 / (12 * m);
    else
        % PSF is small
        % Assume Gaussian
        sigma3_sqr = 1 / (2 * sqrt(pi)) *  1 / (12 * m);
    end

    % Centroid Uncertainity
    sigma_c_x_sqr = (x_c^2 * sigma1_sqr) + sigma2_x_sqr + sigma3_sqr;
    sigma_c_x = sqrt(sigma_c_x_sqr);
    sigma_c_y_sqr = (y_c^2 * sigma1_sqr) + sigma2_y_sqr + sigma3_sqr;
    sigma_c_y = sqrt(sigma_c_y_sqr);
    sigma_c = [sigma_c_x, sigma_c_y];

    if isscalar(background)
        sigma_b_sqr = 0;
    else
        sigma_b_sqr = var(background(:));
    end

    % Photometric Uncertainity
    sigma_s_sqr = m * (sigma_sqr + sigma_b_sqr);
    sigma_s = sqrt(sigma_s_sqr);

    % SNR
    % SNR_ph = S / (sqrt(m) * sigma);
    SNR = sHat / ( sqrt( m * sigma_sqr + sHat + m*sum(background(:)) ) );
end