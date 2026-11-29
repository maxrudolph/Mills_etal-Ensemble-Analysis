function ensembleFile = reproduceInversion(name, outRoot, varargin)
%REPRODUCEINVERSION Run one inversion from reproduceRuns in <outRoot>/<name>.
%
%   reproduceInversion('pc_0.02', '/path/to/output')
%   reproduceInversion('pc_0.02', '/path/to/output', 'numSteps', 1e5)  % quick test
%
% Optional name-value pairs override the settings in reproduceRuns (e.g.
% numSteps, saveSkip). Writes <outRoot>/<name>/Ensemble_<name>.mat and
% returns its full path. Run reproduceSetup(outRoot) once first.
if nargin < 2 || isempty(outRoot), outRoot = pwd; end
run = getRun(name, varargin{:});
setPaths(outRoot);

runDir = fullfile(outRoot, name);
if ~exist(runDir,'dir'), mkdir(runDir); end
oldDir = cd(runDir); cleanup = onCleanup(@() cd(oldDir));

fprintf('Run %s: %s\n', run.name, run.paper);
disp(run);
switch run.data
    case 'synthetic'
        dataFile = createSyntheticData(run.noise,'subStructChoice',run.subStruct);
    case 'field'
        dataFile = loadFieldData('subStructChoice',run.subStruct);
        close all
end
ensembleFile = ['Ensemble_' run.name '.mat'];
t = tic;
inversion(dataFile, 'priorOn',run.priorOn, 'priorChoice',run.priorChoice, ...
    'piecewiseLinear',run.piecewiseLinear, 'maxLayers',run.maxLayers, ...
    'depthMin',run.depthMin, 'depthMax',run.depthMax, 'logHMin',run.logHMin, ...
    'numSteps',run.numSteps, 'saveSkip',run.saveSkip, 'outputFile',ensembleFile);
fprintf('Run %s finished in %.1f hours: %s\n', run.name, toc(t)/3600, fullfile(runDir,ensembleFile));
ensembleFile = fullfile(runDir, ensembleFile);
end

function run = getRun(name, varargin)
runs = reproduceRuns();
i = find(strcmp({runs.name}, name));
if isempty(i)
    error('reproduceInversion:name','Unknown run "%s". Runs: %s', name, strjoin({runs.name}, ', '));
end
run = runs(i);
for k = 1:2:numel(varargin)
    if ~isfield(run, varargin{k})
        error('reproduceInversion:override','Unknown setting "%s".', varargin{k});
    end
    run.(varargin{k}) = varargin{k+1};
end
end

function setPaths(outRoot)
repo = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo,'Step1DataGenerationScripts'), fullfile(repo,'Step1.1FieldData'), ...
    fullfile(repo,'Step2InversionScripts'), fullfile(repo,'Step3AnalysisScripts'));
mexDir = fullfile(outRoot,'mexbin');
if ~exist(fullfile(mexDir, ['calculateRho1D11_mex.' mexext]),'file')
    error('reproduceInversion:mex','No compiled MEX in %s. Run reproduceSetup(''%s'') first.', mexDir, outRoot);
end
addpath(mexDir, '-begin');
end
