function reproduceFigures(outRoot, which)
%REPRODUCEFIGURES Render the paper's Step 4 figures from the reproduced runs.
%
%   reproduceFigures('/path/to/output')            % all figures
%   reproduceFigures('/path/to/output', 'Figure2') % one script, every set it appears in
%
% Runs the Step4FigurePlottingScripts/Figure*.m scripts on the Ensemble_ and
% Analysis_ files written by reproduceInversion and reproduceAnalysis.
% Main-text figures go to <outRoot>/figures/main and the supplement versions
% (piecewise linear, prior sampling) to <outRoot>/figures/supplement, because
% the scripts save under fixed names such as Figure2.pdf.
if nargin < 1 || isempty(outRoot), outRoot = pwd; end
if nargin < 2, which = ''; end
repo = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo,'Step1DataGenerationScripts'), fullfile(repo,'Step1.1FieldData'), ...
    fullfile(repo,'Step2InversionScripts'), fullfile(repo,'Step3AnalysisScripts'), ...
    fullfile(repo,'Step4FigurePlottingScripts'));
addpath(fullfile(outRoot,'mexbin'), '-begin');
% The scripts add folders relative to the repository root; they're already on the path.
warning('off','MATLAB:mpath:nameNonexistentOrNotADirectory');

synthetic = {'0.02','0.05','0.1'};
figs = {
    % set          script            runs                                                       titles
    'main'       'Figure1'        {'pc_0.02','pc_0.05','pc_0.1'}                               synthetic
    'main'       'Figure2'        {'pc_0.02','pc_0.05','pc_0.1'}                               synthetic
    'main'       'Figure3'        {'pc_0.02','pc_0.05','pc_0.1'}                               synthetic
    'main'       'Figure4'        {'pc_0.02','pc_0.05','pc_0.1'}                               synthetic
    'main'       'Figure1_field'  {'field_wauchope'}                                           {'wauchope'}
    'main'       'Figure2_field'  {'field_wauchope'}                                           {'1.0'}
    'main'       'Figure3_field'  {'field_wauchope'}                                           {'1.0'}
    'main'       'Figure4_field'  {'field_wauchope'}                                           {'1.0'}
    'supplement' 'Figure1'        {'pl_0.02','pl_0.05','pl_0.1'}                               synthetic
    'supplement' 'Figure2'        {'pl_0.02','pl_0.05','pl_0.1'}                               synthetic
    'supplement' 'Figure3'        {'pl_0.02','pl_0.05','pl_0.1'}                               synthetic
    'supplement' 'Figure4'        {'pl_0.02','pl_0.05','pl_0.1'}                               synthetic
    'supplement' 'Figure1_PRIOR'  {'prior_synthetic','prior_field_uniform','prior_field_normal'} ...
                                  {'Three Layer Synthetic','Wauchope - Uniform','Wauchope - Normal'}
    };
runs = reproduceRuns();
failed = {};
for k = 1:size(figs,1)
    [figSet, script, names, titles] = figs{k,:};
    if ~isempty(which) && ~strcmp(script, which), continue, end
    in.files = cellfun(@(n) [n '.mat'], names, 'UniformOutput', false);
    in.prefix = cellfun(@(n) [fullfile(outRoot, n) filesep], names, 'UniformOutput', false);
    in.titles = titles;
    in.exactKnown = arrayfun(@(n) runs(strcmp({runs.name}, n{1})).exactKnown, names);
    figDir = fullfile(outRoot, 'figures', figSet);
    if ~exist(figDir,'dir'), mkdir(figDir); end
    fprintf('%s/%s: %s\n', figSet, script, strjoin(names, ', '));
    t = tic;
    oldDir = cd(figDir);   % the scripts save into the current folder
    try
        renderFigure(script, in);
        fprintf('%s/%s done in %.1f minutes\n', figSet, script, toc(t)/60);
    catch err
        fprintf(2, '%s/%s FAILED: %s\n', figSet, script, getReport(err, 'extended', 'hyperlinks', 'off'));
        failed{end+1} = [figSet '/' script]; %#ok<AGROW>
    end
    cd(oldDir);
    close all
end
if ~isempty(failed)
    error('reproduceFigures:failed', 'Failed: %s', strjoin(failed, ', '));
end
end

function renderFigure(script, figureInput) %#ok<INUSD> read by the script
% Each script starts with clearvars -except figureInput, so it gets this
% function's workspace to itself.
run(script);
end
