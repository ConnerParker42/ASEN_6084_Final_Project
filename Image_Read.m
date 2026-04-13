function [image_raw, image_double] = Image_Read(filename, plotFlag)
% Image_Read Reads in image data into a matrix of pixel intensity
%   Handles (png, jpg, bmp, tif)
%
%   Inputs: 
%       filename     - path to image
%       plotFlag     - flag to plot image, set true to plot
%
%   Outputs: 
%       image_raw    - raw image matrix 
%       image_double - image matrix converted to double for calculations

    % Validate the input filename
    if (~ischar(filename) && ~isstring(filename)) || isempty(filename)
        error('Invalid filename: must be a non-empty string.');
    end

    % Read in File and convert to double
    image_raw = imread(filename);
    image_double = mean(image_raw, 3, "double");
    
    % Plot if flagged
    if plotFlag

        figure()
        imagesc(image_raw)
        title("Raw Image (Colored)")

        figure()
        imagesc(image_double)
        colorbar;
        colormap("gray")
        title("Raw Image (Gray Scaled)")
    end
    
end