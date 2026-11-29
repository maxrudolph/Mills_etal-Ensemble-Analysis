clearvars -except figureInput; % figureInput: see reproduce/reproduceFigures.m
close all;

% file_prefix = '~/Box/Davis/Students/Chris Mills/MCMC Box Shared Folder/Ensembles/Ensembles_09132021/';
% file_prefix = '../Ensembles_09132021/';
% file_prefix = '../Ensembles_02082023/';
file_prefix = './';

filenames = {
    '3LayerA__hierarchical-1_rhoPrior-1_0.02.mat',
'3LayerA__hierarchical-1_rhoPrior-1_0.05.mat',
'3LayerA__hierarchical-1_rhoPrior-1_0.1.mat'
    };
titles = {'0.02','0.05','0.1','0.2','-'};
if exist('figureInput','var') % set by reproduce/reproduceFigures.m
    file_prefix = figureInput.prefix; filenames = figureInput.files; titles = figureInput.titles;
    if isfield(figureInput,'exactKnown'), exact_known = figureInput.exactKnown; end
end
numEnsembles = length(filenames);

t = tiledlayout(3,numEnsembles);
t.TileSpacing = 'compact';
t.Padding = 'compact';
figure1 = gcf();
figure1.Position(3:4) = [660 400];
set(gcf,'color','white');
% load([panelPrefix(file_prefix,1) 'Ensemble_' filenames{1}],'results')

% Assumes the following order of plots:
% 'Exact solution', 'MS Mean','MS Median','MS Max Likelihood'.'DS Best Fit','DS Median'
C = [0 0 0;
    colororder()
    ];

line_widths = {1.5,1.5,1.5,1.5,1.5,1.5,1.5};
line_styles = {'-','-','--',':'};%,'--','-'};
ind = [1,2,4,4,4,2,3,4];
displayNames = {'k-Means centroid 1','k-Means centroid 2','k-medians centroid 1','k-medians centroid 2'};

h=[];
for i = 1:numEnsembles
    load([panelPrefix(file_prefix,i) 'Analysis_' filenames{i}]);
    load([panelPrefix(file_prefix,i) 'Ensemble_' filenames{i}],...
        'results','data','forwardModel','options','pBounds');
    if options.piecewiseLinear
        forwardModel = @(a,b,c) piecewiseLinearWrapper(a,b,c,forwardModel,pBounds);
    end

    %allClusterSets = {KMModelsEuclid, KMModelsMan, KMedoidsEuclid, KMedoidsManhattan};
    for j=1:length(allClusterSets)
        clusterset_weighted_errors = cellfun( @(x) x.wre2n,allClusterSets{j} );
        [~,ind1] = sort(clusterset_weighted_errors(2:end)); %sort weighted errors in 2nd position through end - 1st position is true solution, 2nd through end are clustering results.
        allClusterSets{j}(2:end) = allClusterSets{j}(ind1+1);
        allClusterSets{j}{1} = allModels{1};
        for k=2:length(allClusterSets{j})
            if j==1
                allClusterSets{j}{k}.displayName = ['k-Means ' allClusterSets{j}{k}.displayName];
            else
                allClusterSets{j}{k}.displayName = ['k-Medians ' allClusterSets{j}{k}.displayName];
            end
            allClusterSets{j}{k}.color = C(ind(j+1),:);
            allClusterSets{j}{k}.lineStyle = line_styles{k};
        end
        allClusterSets{j}{1}.color = C(1,:);% exact solution
        allClusterSets{j}{1}.lineStyle = '-';
    end
    allModels = {allClusterSets{1}{:},allClusterSets{2}{2:end}};
    % 

    nexttile(i)
    for j=1:length(allModels) % re-assign colors based on indexing into color order above
        %allModels{j}.color = C(ind(j),:);
        %allModels{j}.lineStyle = line_styles{j};
        if j>1
           % allModels{j}.displayName = displayNames{j-1};
        end
    end
    titles{i}
    cellfun( @(x) x.displayName,allModels,'UniformOutput',false)
    importantNumbers = misfitPanel(ewre2n, results,data,forwardModel,allModels,...
        2*i-1,titles{i},line_widths);
    round(importantNumbers,2)

    nexttile(i+numEnsembles,[2 1])
    modelSpacePanel(binCenters,numElements,allModels,2*i,line_widths,options.piecewiseLinear,pBounds);
    %     colormap(crameri('lajolla'));
    colormap(flipud(gray));
    if i == 3
        legend('location','southeast')
        lgd = legend('location','southeast');
        lgd.FontSize = 7;
    end
end
nexttile(1); xticks([.01 .02 .03 .04 .05 .1]);
nexttile(2); xticks([.05 .1 .2]);
nexttile(3); xticks(0.1:0.1:0.4);

nexttile(1)
ylabel('Probability');
nexttile(numEnsembles+1);
ylabel('Depth (m)');
nexttile(numEnsembles*2)
c=colorbar();
c.Label.String = 'Probability (normalized)';


%% Save the figure
figure(figure1);
set(gcf,'Visible','off');
set(gcf,'Renderer','painters');
exportgraphics(t,'Figure3.eps');
exportgraphics(t,'Figure3.pdf');
set(gcf,'Renderer','opengl');

set(gcf,'Visible','on');