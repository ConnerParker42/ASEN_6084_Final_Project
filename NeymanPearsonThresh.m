function [sigma] = NeymanPearsonThresh(prob_false_alarm)
% NeymanPearsonThresh calculate Neyman Pearson Threshold
%   Calculate the number of sigmas away from mean to get the desired
%   probability of false alarm
%
%   Inputs: 
%       prob_false_alarm    - probability of false alarm
%   Outputs: 
%       sigma   - spread from mean in a Gaussian to get probability of
%           false alarm

    % Validate input probability
    if prob_false_alarm <= 0 || prob_false_alarm >= 1
        error('Probability of false alarm must be in the range (0, 1)');
    end
    sigma = norminv(1 - prob_false_alarm);
end