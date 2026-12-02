%   This code is modified based on "MICROSTATELAB: The EEGLAB toolbox for resting-state microstate 
%   analysis by Thomas Koenig and Delara Aryan",We have reference MICROSTATELAB within the Materials and
%   Methods section 
%   %   Based on EEGLAB and MICROSTATELAB: The EEGLAB toolbox for resting-state microstate analysis
%   Version 1.0
% ---------------------------------
% 

clear variables
close all
clc

%% PART 1 - Make updates here
%% 1. Set clustering, backfitting, and sorting parameters

% Set clustering parameters
ClustPar.UseAAHC = false;               % true = AAHC, false = kmeans
ClustPar.MinClasses = 4;                % minimum number of clusters to identify
ClustPar.MaxClasses = 4;                % maximum number of clusters to identify
ClustPar.Restarts = 20;                 % number of times kmeans algorithm is restarted (ignored if using AAHC)
ClustPar.MaxMaps = inf;                 % maximum number of data samples to use to identify clusters
ClustPar.GFPPeaks = true;               % whether clustering should be limited to global field power peaks
ClustPar.IgnorePolarity = true;         % whether maps of inverted polarities should be considered part of the same cluster
ClustPar.Normalize = true;              % Set to false if using AAHC

% Set backfitting parameters
FitPar.Classes = ClustPar.MinClasses:ClustPar.MaxClasses;   % cluster solutions to use for backfitting
FitPar.PeakFit = false;%ClustPar.GFPPeaks or  false              % whether to backfit only on global field power peaks
FitPar.lambda = 0.3;                                        % smoothness penalty - ignored if FitPar.PeakFit = 1
FitPar.b = 30;                                              % smoothing window (ms) - ignored if FitPar.PeakFit = 1
    
% Template sorting - by default, 4-6 cluster solutions will be sorted by
% Koenig 2002 maps and 7 cluster solution will be sorted by Custo maps
% NOTE: If more than 7 maps are identified, please either update 
% the "TemplateNames" and "SortClasses" variables below with your own
% template, or use the interactive explorer to manually sort maps.
TemplateNames = {'Koenig2002'};
SortClasses   = {4   };

%% PART 2 - Not intended to be edited by novice users
%% 2. Get input directory and create output directories
% Set path to directory containing group folders
inputDir = uigetdir([], 'Directory containing group folders');

if inputDir == 0;    return; end
groupFolders = dir(inputDir);
groupFolders = groupFolders(~matches({groupFolders.name}, {'.', '..'}));
nGroups = length(groupFolders);
groupNames = cell(1, nGroups);
condNames = cell(1, nGroups);
dataDirs = cell(1, nGroups);
for i=1:nGroups
    groupDir = fullfile(inputDir, groupFolders(i).name);
    groupNames{i} = groupFolders(i).name;
    condFolders = dir(groupDir);
    condFolders = condFolders(~matches({condFolders.name}, {'.', '..'}));    
    condNames{i} = {condFolders.name};
    dataDirs{i} = cellfun(@(x) fullfile(groupDir, x), condNames{i}, 'UniformOutput', false);
end

% Set save output path
saveDir = uigetdir([], 'Directory to save results');
if saveDir == 0;    return; end

% Make sub-directory with current date and time
subDir = fullfile(saveDir, [char(datetime('now', 'Format', 'yyyy-MM-dd_HH-mma')) '_Microstate Analysis']);
mkdir(subDir);

% Make new directories to store results
subjDir = fullfile(subDir, '1_Set files with microstate maps per dataset');
meanDir = fullfile(subDir, '2_Set files with mean microstate maps');
subjFigDir = fullfile(subDir, '3_Png files with microstate maps per dataset');
meanFigDir = fullfile(subDir, '4_Png files with mean microstate maps');
quantDir = fullfile(subDir, '5_Csv files of temporal dynamics parameters');
quantFigDir = fullfile(subDir, '6_Png files of plotted temporal dynamics parameters');

mkdir(subjDir);
mkdir(meanDir);
mkdir(subjFigDir);
mkdir(meanFigDir);
mkdir(quantDir);
mkdir(quantFigDir);

% Save copy of current script to output folder to document which parameters were used
scriptPath = [mfilename('fullpath') '.m'];
copyfile(scriptPath, subDir);

% Start EEGLAB and MICROSTATELAB
[ALLEEG, EEG, CURRENTSET, ALLCOM] = eeglab('nogui');
eegplugin_microstatelab;

GroupIdx = cell(1, nGroups);
lastGroupIdx = 1;

%% 3. Load datasets and update subject, group, and condition info
for i=1:nGroups

    for j=1:numel(dataDirs{i})
        setFiles = dir(fullfile(dataDirs{i}{j}, '*.set'));
        setFilenames = {setFiles.name};

        % Load datasets
        fprintf('Loading datasets in group %s, condition %s...\n', groupNames{i}, condNames{i}{j});
        EEG = pop_loadset('filename', setFilenames, 'filepath', dataDirs{i}{j});
        [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET);
        currGroupIdx = lastGroupIdx:numel(ALLEEG);

        % Update group and condition info for all sets
        fprintf('Updating group and condition information for group %s, condition %s...\n', groupNames{i}, condNames{i}{j});
        for k=1:numel(currGroupIdx)
            [EEG, ALLEEG, CURRENTSET] = eeg_retrieve(ALLEEG, currGroupIdx(k));
            filename = EEG.filename(1:strfind(EEG.filename, '.')-1);
            idx = strfind(filename, '_');
            if isempty(idx)
                EEG.subject = filename;
            else
                EEG.subject = filename(1:idx-1);
            end
            EEG.group = groupNames{i};
            EEG.condition = condNames{i}{j};
            [ALLEEG,EEG,CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET);
            
        end

        GroupIdx{i} = [GroupIdx{i} {currGroupIdx}];
        lastGroupIdx = numel(ALLEEG) + 1;
    end                   
end

AllSubjects = 1:numel(ALLEEG);

%% 4. Identify individual microstate maps for each subject
disp('Identifying microstates for all sets...');
[EEG, CURRENTSET] = pop_FindMSMaps(ALLEEG, AllSubjects, 'ClustPar', ClustPar);
[ALLEEG,EEG,CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET);

%% 5. Identify mean microstate maps for each group/condition
GroupMeanIdx = cell(1, nGroups);
for i=1:nGroups
    for j=1:numel(condNames{i})
        fprintf('Identifying mean maps for group %s, condition %s...\n', groupNames{i}, condNames{i}{j});
        EEG = pop_CombMSMaps(ALLEEG, GroupIdx{i}{j}, 10, 'MeanName', ['Mean_' groupNames{i} '_' condNames{i}{j}], 'IgnorePolarity', ClustPar.IgnorePolarity);
        [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET,'gui','off');
        GroupMeanIdx{i} = [GroupMeanIdx{i} CURRENTSET];
    end    
end

%% 6. Identify grand mean microstate maps for each group
GrandMeanIdx = zeros(1, nGroups);
for i=1:nGroups
    if numel(condNames{i}) > 1
        fprintf('Identifying grand mean maps for group %s across conditions...\n', groupNames{i});
        EEG = pop_CombMSMaps(ALLEEG, GroupMeanIdx{i}, 10, 'MeanName', ['GrandMean_' groupNames{i}], ...
            'IgnorePolarity', ClustPar.IgnorePolarity);
        [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET,'gui','off');
        GrandMeanIdx(i) = CURRENTSET;
    else
        GrandMeanIdx(i) = GroupMeanIdx{i};
    end
end

%% 7. Identify grand grand mean microstate maps across all groups and conditions
if nGroups > 1
    disp('Identifying grand grand mean maps across all groups and conditions...');
    EEG = pop_CombMSMaps(ALLEEG, GrandMeanIdx, 10, 'MeanName','GrandGrandMean', 'IgnorePolarity', ClustPar.IgnorePolarity);
    [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET,'gui','off');
    GrandGrandMeanIdx = CURRENTSET;
else
    GrandGrandMeanIdx = GrandMeanIdx;
end

%% 8. Sorting
% Sort the grand grand mean maps by the specified published template(s)
disp('Sorting grand grand mean maps by published templates...');
for i=1:numel(TemplateNames)
    [ALLEEG, EEG, CURRENTSET] = pop_SortMSMaps(ALLEEG, GrandGrandMeanIdx, 'TemplateSet', TemplateNames{i}, 'Classes', SortClasses{i}, 'IgnorePolarity', ClustPar.IgnorePolarity);
    [ALLEEG,EEG,CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET);
end

% Sort the individual, mean, and grand mean maps by the grand grand mean maps
disp('Sorting subject, mean, and grand mean maps by grand grand mean maps...');
[ALLEEG, EEG, CURRENTSET] = pop_SortMSMaps(ALLEEG, 1:numel(ALLEEG)-1, 'TemplateSet', GrandGrandMeanIdx, 'Classes', ClustPar.MinClasses:ClustPar.MaxClasses, 'IgnorePolarity', ClustPar.IgnorePolarity);
[ALLEEG,EEG,CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET);

%% 8. Save set files with microstates data and figures with microstate plots
warning('off', 'MATLAB:print:UIControlsScaled');
for i=1:nGroups
    for j=1:numel(condNames{i})
        currGroupIdx = GroupIdx{i}{j};
        fprintf('Plotting and saving maps for group %s, condition %s...\n', groupNames{i}, condNames{i}{j});
        for k=1:numel(currGroupIdx)
            % Save figures with individual microstate maps
            fig = pop_ShowIndMSMaps(ALLEEG, currGroupIdx(k), 'Classes', ClustPar.MinClasses:ClustPar.MaxClasses, 'Visible', false);
            saveas(fig, fullfile(subjFigDir, [ALLEEG(currGroupIdx(k)).filename(1:end-4) '.png']));
            close(fig);
    
            % Save individual set files with microstates data    
            pop_saveset(ALLEEG(currGroupIdx(k)), 'filename', ALLEEG(currGroupIdx(k)).filename, 'filepath', subjDir);
        end

        % Save figures with mean microstate maps
        fig = pop_ShowIndMSMaps(ALLEEG, GroupMeanIdx{i}(j), 'Classes', ClustPar.MinClasses:ClustPar.MaxClasses, 'Visible', false);
        saveas(fig, fullfile(meanFigDir, [ALLEEG(GroupMeanIdx{i}(j)).setname '.png']));
        close(fig);
    
        % Save mean set files with microstates data
        pop_saveset(ALLEEG(GroupMeanIdx{i}(j)), 'filename', [ALLEEG(GroupMeanIdx{i}(j)).setname '.set'], 'filepath', meanDir);
    end    

    % Save figures with grand mean microstate maps        
    fprintf('Plotting and saving grand mean maps for group %s...\n', groupNames{i});   
    fig = pop_ShowIndMSMaps(ALLEEG, GrandMeanIdx(i), 'Classes', ClustPar.MinClasses:ClustPar.MaxClasses, 'Visible', false);
    saveas(fig, fullfile(meanFigDir, [ALLEEG(GrandMeanIdx(i)).setname '.png']));
    close(fig);

    % Save grand mean set files with microstates data
    pop_saveset(ALLEEG(GrandMeanIdx(i)), 'filename', [ALLEEG(GrandMeanIdx(i)).setname '.set'], 'filepath', meanDir);
end

% Save figures with grand grand mean microstate maps

disp('Plotting and saving grand grand mean maps...');
fig = pop_ShowIndMSMaps(ALLEEG, GrandGrandMeanIdx, 'Classes', ClustPar.MinClasses:ClustPar.MaxClasses, 'Visible', false);
saveas(fig, fullfile(meanFigDir, [ALLEEG(GrandGrandMeanIdx).setname '.png']));
close(fig);
% Save grand mean set files with microstates data
pop_saveset(ALLEEG(GrandGrandMeanIdx), 'filename', [ALLEEG(GrandGrandMeanIdx).setname '.set'], 'filepath', meanDir);

%% 9. Backfit and quantify temporal dynamics
disp('Backfitting and extracting temporal dynamics...');

% Backfit using individual microstate maps
[EEG, CURRENTSET] = pop_FitMSMaps(ALLEEG, AllSubjects, 'TemplateSet', 'own', 'FitPar', FitPar);
[ALLEEG,EEG,CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET);
IndStats = cell(1, length(FitPar.Classes));
for c=1:length(FitPar.Classes)
    filename = sprintf('TemporalParameters_%i classes_IndividualTemplates', FitPar.Classes(c));
    % save results to csv
    IndStats{c} = pop_SaveMSParameters(ALLEEG, AllSubjects, 'Classes', FitPar.Classes(c), 'Filename', fullfile(quantDir, [filename '.csv']));
    % save plotted temporal parameters
    fig = pop_ShowMSParameters(ALLEEG, AllSubjects, 'Classes', FitPar.Classes(c), 'Visible', false);                    
    saveas(fig, fullfile(quantFigDir, [filename '.png']));
    close(fig);
end

% Backfit using grand grand mean microstate maps
[EEG, CURRENTSET] = pop_FitMSMaps(ALLEEG, AllSubjects, 'TemplateSet', GrandGrandMeanIdx, 'FitPar', FitPar);
[ALLEEG,EEG,CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET);
GrandGrandMeanStats = cell(1, length(FitPar.Classes));
for c=1:length(FitPar.Classes)
    filename = sprintf('TemporalParameters_%i classes_GrandGrandMeanTemplate', FitPar.Classes(c));
    % save results to csv
    GrandGrandMeanStats{c} = pop_SaveMSParameters(ALLEEG, AllSubjects, 'Classes', FitPar.Classes(c), 'Filename', fullfile(quantDir, [filename '.csv']));
    % save plotted temporal parameters
    fig = pop_ShowMSParameters(ALLEEG, AllSubjects, 'Classes', FitPar.Classes(c), 'Visible', false);                    
    saveas(fig, fullfile(quantFigDir, [filename '.png']));
    close(fig);
end

% Backfit using published microstate maps
tmpFitPar = FitPar;
TemplateStats = cell(1, numel(TemplateNames));
for i=1:numel(TemplateNames)
    tmpFitPar.Classes = SortClasses{i};
    [EEG, CURRENTSET] = pop_FitMSMaps(ALLEEG, AllSubjects, 'TemplateSet', TemplateNames{i}, 'FitPar', tmpFitPar);
    [ALLEEG,EEG,CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET);
    tempStats = cell(1, length(tmpFitPar.Classes));
    for c=1:length(tmpFitPar.Classes)
        filename = sprintf('TemporalParameters_%i classes_%s', tmpFitPar.Classes(c), TemplateNames{i});
        % save results to csv
        tempStats{c} = pop_SaveMSParameters(ALLEEG, AllSubjects, 'Classes', tmpFitPar.Classes(c), 'Filename', fullfile(quantDir, [filename '.csv']));
        % save plotted temporal parameters
        fig = pop_ShowMSParameters(ALLEEG, AllSubjects, 'Classes', tmpFitPar.Classes(c), 'Visible', false);                    
        saveas(fig, fullfile(quantFigDir, [filename '.png']));
        close(fig);
    end
    TemplateStats{i} = tempStats;
end

%% 10. Export microstate maps to Ragu
for c=FitPar.Classes
    pop_RaguMSMaps(ALLEEG, AllSubjects, 'Classes', c);
end
