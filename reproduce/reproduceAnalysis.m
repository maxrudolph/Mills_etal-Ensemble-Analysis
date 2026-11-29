function analysisFile = reproduceAnalysis(name, outRoot)
%REPRODUCEANALYSIS Run the ensemble analysis for one run from reproduceRuns.
%
%   reproduceAnalysis('pc_0.02', '/path/to/output')
%
% Reads <outRoot>/<name>/Ensemble_<name>.mat and writes
% <outRoot>/<name>/Analysis_<name>.mat. Runs with clustering use
% ensembleAnalysisMaster, the others ensembleAnalysisMaster_noClustering.
if nargin < 2 || isempty(outRoot), outRoot = pwd; end
runs = reproduceRuns();
run = runs(strcmp({runs.name}, name));
if isempty(run)
    error('reproduceAnalysis:name','Unknown run "%s".', name);
end
repo = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo,'Step1DataGenerationScripts'), fullfile(repo,'Step1.1FieldData'), ...
    fullfile(repo,'Step2InversionScripts'), fullfile(repo,'Step3AnalysisScripts'));
addpath(fullfile(outRoot,'mexbin'), '-begin');

runDir = fullfile(outRoot, name);
oldDir = cd(runDir); cleanup = onCleanup(@() cd(oldDir));
ensembleFile = ['Ensemble_' name '.mat'];
if ~exist(ensembleFile,'file')
    error('reproduceAnalysis:missing','%s not found in %s.', ensembleFile, runDir);
end
t = tic;
if isempty(gcp('nocreate'))
    % The appraisal parfor (ksdensity at each depth) uses this pool; each
    % worker is a full MATLAB process, so keep it small enough that several
    % analyses can share a machine.
    parpool('Processes', 10);
end
if run.clustering
    ensembleAnalysisMaster(ensembleFile, run.exactKnown);
else
    ensembleAnalysisMaster_noClustering(ensembleFile, run.exactKnown);
end
analysisFile = fullfile(runDir, ['Analysis_' name '.mat']);
fprintf('Analysis of %s finished in %.1f minutes: %s\n', name, toc(t)/60, analysisFile);
end
