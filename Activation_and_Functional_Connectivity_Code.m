% Run fNIRS feature extraction with the MATLAB Run button (F5).
% Results are returned to the workspace as results.
% Select the data root containing T1, T2 and T3 if it is not beside this file.

samplingRate = 3.90625;
% The stored signals span -5 to 15 s relative to block onset, so this window is
% on the stored time axis: [5 15] s here corresponds to 0-10 s post-stimulus,
% which is the averaging window reported in the Methods.
timeWindow = [5 15];
dataRoot = fileparts(mfilename('fullpath'));

if ~isfile(fullfile(dataRoot, 'T1', 'CI', 'Spline', 'data.mat'))
    selectedDataRoot = uigetdir(dataRoot, 'Select the data root containing T1, T2 and T3');
    if isequal(selectedDataRoot, 0)
        disp('Feature extraction cancelled.');
        return;
    end
    dataRoot = selectedDataRoot;
end

fprintf('Extracting fNIRS features from %s\n', dataRoot);
results = extractFeatures(dataRoot, samplingRate, timeWindow);
fprintf('Finished. Features are available in the workspace variable results.\n');

function results = extractFeatures(dataRoot, samplingRate, timeWindow)
% Extract fNIRS activation, connectivity and node-degree features.
%   Reads T1/T2/T3, CI/GT, Spline/data.mat.
%   Each file contains NIRS.oxy1 (music) and NIRS.oxy2 (story) cells.
%   Each cell represents one participant in the original acquisition order.
%   Signals must be time x channel x trial, or time x 1 x channel x trial.
%   Called by the script entry point above.
%
%   Optional SAMPLINGRATE defaults to 3.90625 Hz and TIMEWINDOW to [5 15] s.
%   Sample indices follow the original convention round(time * samplingRate).
%   Activation is the temporal mean in source concentration units.
%   Connectivity retains positive Pearson correlations; negative edges are
%   zero and invalid edges are NaN. Valid channels have self correlation 1.
%   Degree counts positive valid edges, including one self connection per
%   valid channel. Invalid nodes have NaN degree. Within-ROI connectivity
%   averages the full block, including the diagonal.
%
%   Results are indexed by group, visit, task and participant, for example
%   results.CI.T1.music(1).activation (channel x trial), connectivity
%   (channel x channel x trial), and nodeDegree (channel x trial).
%   Original participant and trial indices are retained; no pooling occurs.
%   Dataset-specific exclusions below refer to channels AFTER removal of
%   the extra channel in T2/CI participant 5. Verify these for other datasets.
%   Requires MATLAB R2018b or newer. Uses base MATLAB functions only.

if nargin < 1
    error('fNIRS_feature_extraction:MissingDataRoot', 'Provide the directory containing T1, T2 and T3.');
end
if nargin < 2
    samplingRate = 3.90625;
end
if nargin < 3
    timeWindow = [5 15];
end
validateattributes(samplingRate, {'numeric'}, {'scalar','real','finite','positive'});
validateattributes(timeWindow, {'numeric'}, {'vector','numel',2,'real','finite','nonnegative'});
assert(timeWindow(2) > timeWindow(1), 'Time window must be increasing.');
assert(isfolder(dataRoot), 'Data root does not exist.');
sampleIndices = round(timeWindow(1)*samplingRate):round(timeWindow(2)*samplingRate);
assert(sampleIndices(1) >= 1, 'The time window starts before sample 1.');

badChannels = datasetExclusions();
regions = struct('rightAuditory', [42 41 40 39 38 37], ...
    'leftAuditory', 28:33, 'prefrontal', [1 4 5 8 9 10 14 15 17 3 16 2 6 7 11 12 13 18 19 20], ...
    'leftATL', 28:30, 'leftSPT', 31:33, 'rightATL', 37:39, 'rightSPT', 40:42);
regionNames = fieldnames(regions);
groups = {'CI','GT'};
visits = {'T1','T2','T3'};
tasks = {'music','story'};
signalFields = {'oxy1','oxy2'};
results.metadata = struct('samplingRate', samplingRate, 'timeWindow', timeWindow, ...
    'sampleIndices', sampleIndices, 'channelOrder', 1:42, 'regions', regions, ...
    'badChannels', badChannels, 'sourceFile', 'data.mat');

for groupIndex = 1:numel(groups)
    group = groups{groupIndex};
    for visitIndex = 1:numel(visits)
        visit = visits{visitIndex};
        filePath = fullfile(dataRoot, visit, group, 'Spline', 'data.mat');
        assert(isfile(filePath), 'Missing input file: %s', filePath);
        loaded = load(filePath, 'NIRS');
        assert(isfield(loaded, 'NIRS'), 'Missing NIRS in %s', filePath);
        exclusions = badChannels.(group).(visit);
        for taskIndex = 1:numel(tasks)
            task = tasks{taskIndex};
            field = signalFields{taskIndex};
            assert(isfield(loaded.NIRS, field), 'Missing NIRS.%s in %s', field, filePath);
            participantSignals = loaded.NIRS.(field);
            assert(iscell(participantSignals) && numel(participantSignals) == numel(exclusions), ...
                'Participant count does not match the exclusion table in %s.', filePath);
            for participantIndex = 1:numel(participantSignals)
                signal = double(participantSignals{participantIndex});
                if ndims(signal) == 4
                    assert(size(signal,2) == 1, 'Expected singleton second dimension.');
                    signal = reshape(signal, size(signal,1), size(signal,3), size(signal,4));
                end
                assert(ndims(signal) <= 3 && ~isempty(signal), 'Invalid signal dimensions.');
                if strcmp(group,'CI') && strcmp(visit,'T2') && participantIndex == 5
                    assert(size(signal,2) == 43, 'Expected 43 channels before removing channel 19.');
                    signal(:,19,:) = [];
                end
                assert(size(signal,2) == 42, 'Expected 42 channels in %s participant %d.', filePath, participantIndex);
                assert(sampleIndices(end) <= size(signal,1), 'Time window exceeds signal duration.');
                excludedChannels = exclusions{participantIndex};
                signal(:,excludedChannels,:) = NaN;
                signal(~isfinite(signal)) = NaN;
                windowedSignal = signal(sampleIndices,:,:);
                numberOfTrials = size(windowedSignal,3);
                features = struct();
                features.participantIndex = participantIndex;
                features.trialIndices = 1:numberOfTrials;
                features.excludedChannels = excludedChannels;
                features.activation = reshape(mean(windowedSignal,1),42,numberOfTrials);
                features.connectivity = nan(42,42,numberOfTrials);
                features.nodeDegree = nan(42,numberOfTrials);
                features.regionActivation = nan(numel(regionNames),numberOfTrials);
                features.regionNodeDegree = nan(numel(regionNames),numberOfTrials);
                features.regionConnectivity = nan(numel(regionNames),numel(regionNames),numberOfTrials);
                features.regionNames = regionNames;
                for trialIndex = 1:numberOfTrials
                    trialSignal = windowedSignal(:,:,trialIndex);
                    validChannels = all(isfinite(trialSignal),1) & std(trialSignal,0,1) > 0;
                    connectionMatrix = nan(42);
                    if nnz(validChannels) >= 2
                        connectionMatrix(validChannels,validChannels) = corrcoef(trialSignal(:,validChannels));
                    end
                    connectionMatrix(connectionMatrix < 0) = 0;
                    validChannelIndices = find(validChannels);
                    selfConnectionIndices = sub2ind([42 42], validChannelIndices, validChannelIndices);
                    connectionMatrix(selfConnectionIndices) = 1;
                    nodeDegree = sum(isfinite(connectionMatrix) & connectionMatrix > 0,2);
                    nodeDegree = double(nodeDegree);
                    nodeDegree(~any(isfinite(connectionMatrix),2)) = NaN;
                    features.connectivity(:,:,trialIndex) = connectionMatrix;
                    features.nodeDegree(:,trialIndex) = nodeDegree;
                    for regionIndex = 1:numel(regionNames)
                        channels = regions.(regionNames{regionIndex});
                        features.regionActivation(regionIndex,trialIndex) = mean(features.activation(channels,trialIndex),'omitnan');
                        features.regionNodeDegree(regionIndex,trialIndex) = mean(nodeDegree(channels),'omitnan');
                        for otherRegionIndex = regionIndex:numel(regionNames)
                            otherChannels = regions.(regionNames{otherRegionIndex});
                            block = connectionMatrix(channels,otherChannels);
                            edgeValues = block(:);
                            value = mean(edgeValues,'omitnan');
                            features.regionConnectivity(regionIndex,otherRegionIndex,trialIndex) = value;
                            features.regionConnectivity(otherRegionIndex,regionIndex,trialIndex) = value;
                        end
                    end
                end
                results.(group).(visit).(task)(participantIndex) = features;
            end
        end
    end
end
end

function badChannels = datasetExclusions()
% Original dataset-specific exclusions, indexed by participant cell position.
badChannels.CI.T1{1} = [10 11 17 22 23 24 25 32 33 36 39 40];
badChannels.CI.T1{2} = [];
badChannels.CI.T1{3} = [];
badChannels.CI.T1{4} = [6 7 11 12 20 25 26 27 28 29 30 31 32 33 34 35 36 37 39 41 42];
badChannels.CI.T1{5} = [33];
badChannels.CI.T1{6} = [13 21 22 23 24 25 26 27 30 31 33 34 35 36];
badChannels.CI.T1{7} = [3 9 16 31 32 33 39 41];
badChannels.CI.T1{8} = [];
badChannels.CI.T1{9} = [14 15 16 17 18 19 26 27 29 31 32 33];
badChannels.CI.T2{1} = [1 2 24 32 37 38 41];
badChannels.CI.T2{2} = [3 5 8 9 10 12 13 15 16 17 18 19 32 33 34 35 36 38 39 40 42];
badChannels.CI.T2{3} = [17 28 30 32 33 37 38 39 41];
badChannels.CI.T2{4} = [7 13 17 18 19 20 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42];
badChannels.CI.T2{5} = [39];
badChannels.CI.T2{6} = [];
badChannels.CI.T2{7} = [8 9 22 24 26 27 28 29 30 32 35 39 40 42];
badChannels.CI.T2{8} = [];
badChannels.CI.T2{9} = [7 13 24 26 31 32 33 34 35 36 37];
badChannels.CI.T2{10} = [2 6 7 12 13 18 19 20 23 24 34 39 42];
badChannels.CI.T2{11} = [41];
badChannels.CI.T2{12} = [33];
badChannels.CI.T2{13} = [];
badChannels.CI.T2{14} = [];
badChannels.CI.T3{1} = [35 42];
badChannels.CI.T3{2} = [1 3];
badChannels.CI.T3{3} = [30 31 32 40 41 42];
badChannels.CI.T3{4} = [];
badChannels.CI.T3{5} = [5 8 9 10 14 15 21 25];
badChannels.CI.T3{6} = [];
badChannels.CI.T3{7} = [39];
badChannels.CI.T3{8} = [31 32 39];
badChannels.CI.T3{9} = [];
badChannels.CI.T3{10} = [4 5 7 8 9 10 12 13 14 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42];
badChannels.CI.T3{11} = [22 30];
badChannels.CI.T3{12} = [6 11 13 20 21 22 23 24 26 27 28 29 30 31 32 33 34 35 36 38 39 41 42];
badChannels.GT.T1{1} = [23 33];
badChannels.GT.T1{2} = [16 18 22 24 26 28 29 30 34 35 39 41];
badChannels.GT.T1{3} = [28 29];
badChannels.GT.T1{4} = [1 3 9 10 12 13 15 16 17 18 21 25 26 30 31 35 36 38 39];
badChannels.GT.T1{5} = [6 7 8 9 10 22 23 24 26 27 28 30 34 37 38 39 41];
badChannels.GT.T1{6} = [];
badChannels.GT.T1{7} = [];
badChannels.GT.T2{1} = [];
badChannels.GT.T2{2} = [];
badChannels.GT.T2{3} = [24 28 32 34 35];
badChannels.GT.T2{4} = [24];
badChannels.GT.T2{5} = [34 35];
badChannels.GT.T2{6} = [9 11 12 13 16 17 22 24 26 27 28 29 30 31 32 33 34 35 36 37 40 41 42];
badChannels.GT.T2{7} = [3 11 13 39 40];
badChannels.GT.T3{1} = [];
badChannels.GT.T3{2} = [1 2 3];
badChannels.GT.T3{3} = [];
badChannels.GT.T3{4} = [];
badChannels.GT.T3{5} = [24];
badChannels.GT.T3{6} = [];
end
