function drawCovEllipse(fig, mu, P, nSigma, color)
% DRAWCOVELLIPSE  Draw an nSigma uncertainty ellipse from a 2x2 covariance
%   mu     - [2x1] centre point [x; y]
%   P      - [2x2] covariance matrix (position block)
%   nSigma - number of sigma (e.g. 2 for 95%)
%   color  - plot color

    [V, D]  = eig(P);
    angles  = linspace(0, 2*pi, 100);
    unit    = [cos(angles); sin(angles)];
    ellipse = nSigma * V * sqrt(D) * unit;

    figure(fig)
    plot(mu(1) + ellipse(1,:), mu(2) + ellipse(2,:), '-', ...
        'Color',     color, ...
        'LineWidth', 1.2);
end