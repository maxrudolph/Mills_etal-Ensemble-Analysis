function p = panelPrefix(file_prefix, i)
%PANELPREFIX Folder holding the Ensemble_/Analysis_ files for panel i.
%   file_prefix is either one folder for every panel (char) or a cell array
%   with one folder per panel, as reproduce/reproduceFigures.m passes for
%   runs kept in separate folders.
if iscell(file_prefix), p = file_prefix{i}; else, p = file_prefix; end
end
