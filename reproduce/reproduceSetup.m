function reproduceSetup(outRoot)
%REPRODUCESETUP Prepare an output folder for the reproduction runs: create
%it and compile the MEX forward model into <outRoot>/mexbin. Run once,
%before starting the individual runs (so they don't compile concurrently).
%
%   reproduceSetup('/path/to/output')
if nargin < 1, outRoot = pwd; end
if ~exist(outRoot,'dir'), mkdir(outRoot); end
repo = fileparts(fileparts(mfilename('fullpath')));
mexDir = fullfile(outRoot,'mexbin');
if ~exist(mexDir,'dir'), mkdir(mexDir); end
mex('-outdir', mexDir, fullfile(repo,'Step1DataGenerationScripts','calculateRho1D11_mex.c'));
fprintf('Compiled %s\n', fullfile(mexDir, ['calculateRho1D11_mex.' mexext]));
runs = reproduceRuns();
fprintf('%d runs: %s\n', numel(runs), strjoin({runs.name}, ', '));
end
