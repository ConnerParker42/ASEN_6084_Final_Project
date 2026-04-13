function [MF_scores, sigma_MF] = MatchFilter(image_b, sigma_PSF, sigma_n)
% MatchFilter Applies a Matched Filter assuming a Gaussian PSF.
%   Convolves the image with a PSF-shaped kernel to enhance signal while
%   suppressing noise.
%
%   Inputs: 
%       image_b     - background subtracted image
%       sigma_PSF   - Point spread function spread
%       sigma_n     - read noise spread
% 
%   Outputs: 
%       MF_scores   - Match Filter score image
%       sigma_MF    - Match Filter spread

    fprintf("\n---- Starting Match Filter ----\n\n")
    fprintf("Convolving image with PSF distribution\n")

    % Convolution Kernel Size
    half_window = ceil(3 * sigma_PSF); % [pixels]

    fprintf("Convolution Kernel Size: %d\n", half_window*2)

    % Build Kernel
    [X, Y] = meshgrid(-half_window:half_window, -half_window:half_window);
    PSF = exp(-((X).^2 + (Y).^2) / (2 * sigma_PSF^2));
    PSF = PSF ./ norm(PSF(:)); % using s_hat, alpha = 1
    
    % Apply Match Filter
    % Either convolution
    % MF_scores = conv2(image_b, PSF, "same");
    % FFT version
    % Convolution Theorem: convolution in the pixel domain is mathematically identical to pointwise multiplication in the frequency domain 
    [rows, cols] = size(image_b);
    fft_rows = 2^nextpow2(rows + half_window);
    fft_cols = 2^nextpow2(cols + half_window);
 
    MF_scores_full = ifft2( fft2(image_b, fft_rows, fft_cols) ...
                          .* fft2(PSF,     fft_rows, fft_cols) );
 
    % Crop back to original image size, compensating for kernel offset so
    % the result matches conv2(..., 'same') exactly.
    row_offset = floor((size(PSF, 1) - 1) / 2);
    col_offset = floor((size(PSF, 2) - 1) / 2);
    MF_scores  = real(MF_scores_full(1 + row_offset : rows + row_offset, ...
                                     1 + col_offset : cols + col_offset));
 
    sigma_MF = sigma_n;   % alpha=1, so sqrt(1^2 * (sigma_b^2 + sigma_n^2))
                          % simplifies; if sigma_b contribution is needed,
                          % replace with: sqrt(std(image_b(:))^2 + sigma_n^2)
 
    fprintf("\n---- Match Filter Done ----\n")
end