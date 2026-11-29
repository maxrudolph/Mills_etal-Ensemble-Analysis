function [numElements, binCenters] = modelSpaceHistogram(logRhoPlot, rhoCenters, depthCenters)
%MODELSPACEHISTOGRAM Bivariate histogram of an ensemble in model space.
%   logRhoPlot is (number of depths) x (number of models), and row i is at
%   depth depthCenters(i). The result is the same as
%       hist3([logRhoPlot(:), logDepthPlot(:)], {rhoCenters depthCenters})
%   with logDepthPlot = repmat(depthCenters(:),1,size(logRhoPlot,2)), but
%   without building those two full-size matrices (several GB for 250,000
%   models). Each depth row falls in its own depth bin, so the histogram is
%   one 1-D histogram of log(rho) per depth, using hist3's bin edges
%   (midpoints between centers, outer bins open-ended).
rhoCenters = rhoCenters(:)';
edges = [-Inf, rhoCenters(1:end-1) + diff(rhoCenters)/2, Inf];
numElements = zeros(numel(rhoCenters), numel(depthCenters));
for j = 1:numel(depthCenters)
    numElements(:,j) = histcounts(logRhoPlot(j,:), edges);
end
binCenters = {rhoCenters, depthCenters(:)'};
end
