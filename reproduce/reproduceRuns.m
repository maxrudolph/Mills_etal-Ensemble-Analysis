function runs = reproduceRuns()
%REPRODUCERUNS Settings for the inversions behind the figures in Mills,
%Rudolph and Lekic. Every run uses log10(hMin) = 0.2 and 4e8 steps
%(2e8 burn-in, every 800th step saved).
%
% The layer limit follows Malinverno (2002, Appendix A1):
% maxLayers = log-depth range / (2*log10(hMin)).
%   - synthetic, piecewise constant: 10 layers, 0.1-1e3 m (4 decades)
%   - field data and piecewise linear: 15 layers, 0.1-1e5 m (6 decades)
%
% Fields of each entry:
%   name            run name; files are Ensemble_<name>.mat, Analysis_<name>.mat
%   data            'synthetic' or 'field'
%   subStruct       subsurface structure (subStructGen) or field data set
%   noise           relative noise level for synthetic data
%   piecewiseLinear true for the piecewise-linear parameterization
%   priorOn         true to sample the prior
%   priorChoice     1 = uniform prior on log10(rho), 2 = Normal(3,1)
%   maxLayers, depthMin, depthMax
%   exactKnown      true if the analysis can compare with a known model
%   clustering      true to run the clustering analysis (ensembleAnalysisMaster)
%   paper           where the result appears

synthPC = struct('maxLayers',10,'depthMin',0.1,'depthMax',1e3);
deep    = struct('maxLayers',15,'depthMin',0.1,'depthMax',1e5);

runs = [ ...
    mk('pc_0.02','synthetic','3LayerA',0.02,false,false,1,synthPC,true,true,'Main text: synthetic ensembles, appraisals, clustering, misfit table')
    mk('pc_0.05','synthetic','3LayerA',0.05,false,false,1,synthPC,true,true,'Main text: synthetic ensembles, appraisals, clustering, misfit table')
    mk('pc_0.1', 'synthetic','3LayerA',0.1, false,false,1,synthPC,true,true,'Main text: synthetic ensembles, appraisals, clustering, misfit table')
    mk('field_wauchope','field','Constable1984_Wauchope',1.0,false,false,2,deep,false,true,'Main text: field ensemble, appraisals, clustering')
    mk('pl_0.02','synthetic','3LayerA',0.02,true,false,1,deep,true,true,'Supplement: piecewise-linear ensembles (Figures S1-S5)')
    mk('pl_0.05','synthetic','3LayerA',0.05,true,false,1,deep,true,true,'Supplement: piecewise-linear ensembles (Figures S1-S5)')
    mk('pl_0.1', 'synthetic','3LayerA',0.1, true,false,1,deep,true,true,'Supplement: piecewise-linear ensembles (Figures S1-S5)')
    mk('prior_synthetic','synthetic','3LayerA',0,false,true,1,synthPC,false,false,'Supplement: prior sampling, synthetic setup (Figure S6 A-E)')
    mk('prior_field_uniform','field','Constable1984_Wauchope',1.0,false,true,1,deep,false,false,'Supplement: prior sampling, field setup, uniform prior on rho (Figure S6 F-J)')
    mk('prior_field_normal','field','Constable1984_Wauchope',1.0,false,true,2,deep,false,false,'Supplement: prior sampling, field setup, Normal prior on rho (Figure S6 K-O)')
    ];
end

function r = mk(name,data,subStruct,noise,piecewiseLinear,priorOn,priorChoice,bounds,exactKnown,clustering,paper)
r = struct('name',name,'data',data,'subStruct',subStruct,'noise',noise, ...
    'piecewiseLinear',piecewiseLinear,'priorOn',priorOn,'priorChoice',priorChoice, ...
    'maxLayers',bounds.maxLayers,'depthMin',bounds.depthMin,'depthMax',bounds.depthMax, ...
    'logHMin',0.2,'numSteps',4e8,'saveSkip',800, ...
    'exactKnown',exactKnown,'clustering',clustering,'paper',paper);
end
