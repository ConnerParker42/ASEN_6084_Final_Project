function tracks = TOMHT_Update(tracks, detections, params)

    % 1. Expand all branches of all tracks
    for i = 1:numel(tracks)
        allNewBranches = [];
        for b = 1:numel(tracks(i).branches)
            newB = expandBranch(tracks(i).branches(b), detections, ...
                                params.gateThresh, params.Pd, params.lambda);
            allNewBranches = [allNewBranches, newB];
        end
        tracks(i).branches = allNewBranches;
    end

    % 2. Prune each track's hypothesis tree
    for i = 1:numel(tracks)
        b = tracks(i).branches;
        b = pruneByScore(b, params.maxBranches);
        b = pruneMissed(b,  params.maxMiss);
        b = nScanPrune(b,   params.nScan);
        tracks(i).branches = b;

        % Update confirmed status
        tracks(i).confirmed = any(arrayfun(@(br) ...
            checkConfirmation(br, params.M, params.N), b));
    end

    % 3. Spawn new tentative tracks from unassigned detections
    assignedDets = getAssignedDetections(tracks);
    for j = 1:numel(detections)
        if ~ismember(j, assignedDets)
            tracks(end+1) = initNewTrack(detections{j}, params);
        end
    end

    % 4. Delete dead tracks
    alive  = arrayfun(@(t) isTrackAlive(t, params.maxMiss), tracks);
    tracks = tracks(alive);
end


% --- Strategy 1: N-scan pruning ---
% Drop branch history older than N frames
% (branches that diverged more than N steps ago can't be reconciled)
function branches = nScanPrune(branches, N)
    for i = 1:numel(branches)
        if numel(branches(i).detHist) > N
            branches(i).detHist = branches(i).detHist(end-N+1:end);
        end
    end
end

% --- Strategy 2: Hypothesis pruning by score ---
% Keep only top K branches per track
function branches = pruneByScore(branches, maxBranches)
    [~, idx] = sort([branches.logProb], 'descend');
    keep      = idx(1:min(maxBranches, numel(idx)));
    branches  = branches(keep);
end

% --- Strategy 3: Delete branches with too many misses ---
function branches = pruneMissed(branches, maxMiss)
    keep     = [branches.missCount] <= maxMiss;
    branches = branches(keep);
end


function newBranches = expandBranch(branch, detections, gateThresh, Pd, lambda)
% Pd     = probability of detection (~0.9)
% lambda = false alarm density (clutter rate per unit volume)

    newBranches = [];

    % Predict this branch forward
    branch.kf = kfPredict(branch.kf);

    % --- Missed detection branch ---
    missed          = branch;
    missed.logProb  = branch.logProb + log(1 - Pd);
    missed.missCount= branch.missCount + 1;
    missed.detHist  = [branch.detHist, 0];  % 0 = missed
    newBranches     = [newBranches, missed];

    % --- One branch per gated detection ---
    for j = 1:numel(detections)
        meas = detections{j}.Measurement;

        if ~mahalanobisGate(branch.kf, meas, gateThresh)
            continue;   % outside gate, skip
        end

        [updatedKF, lik] = kfUpdate(branch.kf, meas);

        child          = branch;
        child.kf       = updatedKF;
        child.detHist  = [branch.detHist, j];
        child.missCount= 0;
        % Score = likelihood of meas given track, weighted by Pd vs clutter
        child.logProb  = branch.logProb + log(Pd * lik / lambda);
        newBranches    = [newBranches, child];
    end
end