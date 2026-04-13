function filter = AWGN_Accel_EKF(detection)
% Inputs:
%   detection  - objectDetection with fields:
%                .Measurement      [2x1] = [x; y]
%                .MeasurementNoise [2x2] covariance
%
% Output:
%   filter     - configured trackingEKF ready for predict/correct/distance

    dt = 1;  % update this to match your actual frame interval
    q = 20^2;
    Q = [1/3*q*dt^3*eye(2,2), 1/2*q*dt^2*eye(2,2);
        1/2*q*dt^2*eye(2,2), q*dt*eye(2,2)];

    % --- Build initial state from detection ---
    x0 = [detection.Measurement(1);   % x  position
          detection.Measurement(2);   % y  position
          0;                          % vy velocity (unknown → 0)
          0];                           % vx velocity (unknown → 0)

    % --- Construct the filter ---
    filter = trackingEKF( ...
        @myStateTransition, ...
        @myMeasurement, ...
        x0, ...
        'StateTransitionJacobianFcn', @myStateJacobian, ...
        'MeasurementJacobianFcn',     @myMeasurementJacobian);

    
    % --- Required properties ---
    filter.MeasurementNoise  = detection.MeasurementNoise;
    filter.ProcessNoise      = Q;
    filter.StateCovariance   = diag([detection.MeasurementNoise(1,1), ...
                                     detection.MeasurementNoise(2,2), 50, 50]);
end


function x_next = myStateTransition(x, dt)
% Constant velocity dynamics
% State: [x; y; vx; vy]
%
% x      - current state vector [4x1]
% dt     - time step (seconds)
% x_next - predicted next state [4x1]
    STM   = myStateJacobian(x, dt);  % was undefined before
    x_next = STM * x;
end

function STM = myStateJacobian(x, dt)
% Jacobian of state transition w.r.t. state vector
% d(x_next)/d(x) evaluated at current x

    STM = [eye(2), eye(2,2)*dt;
           zeros(2,2), eye(2)];
end

function z = myMeasurement(x)
% Extract measured quantities from state
% State:       [x; y; vx; vy]
% Measurement: [x; y]

    z = myMeasurementJacobian(x) * x;
end

function H = myMeasurementJacobian(x)
% Jacobian of measurement function w.r.t. state
% d(z)/d(x) evaluated at current x

    H = [1  0  0  0;    % d(meas_x) / d[x, y, vx, vy]
         0  1  0  0];   % d(meas_y) / d[x, y, vx, vy]
end