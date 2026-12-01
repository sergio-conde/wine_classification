%% EXPORT JSON
% Writes the four files the story page and its widget read, in data/:
%   model.json    everything needed to classify a wine in the browser:
%                 scaler, class scores, map projection, the widget's
%                 controls (dials and single-molecule sliders), starting
%                 wines, plausibility cutoff
%   wines.json    the 178 wines: raw values, cultivar, position on the map
%   recipes.json  for every origin -> target pair of cultivars, the naive,
%                 sparse and realistic recipes at P(target) >= 0.5 and 0.9
%   figures.json  what the story's figures need beyond the model:
%                 correlation matrix and molecule tree (chapter 1),
%                 leave-one-out and k-means results, axis composition
%                 (chapter 2)
%
% All model quantities are in standardized units (z = (x - mean) ./ sd,
% with the sample standard deviation, n - 1). Molecule vectors follow the
% order of model.features, control vectors the order of model.controls.
% Cultivars are numbered 1-3 as in the data.
%
% Requires the Statistics and Machine Learning Toolbox and the
% Optimization Toolbox.

clear; clc

wine = loadWine();
model = fitWineModel(wine);
nMolecules = numel(wine.names);
nCultivars = numel(wine.cultivarNames);
outDir = fullfile(fileparts(mfilename('fullpath')), '..', 'data');

% Sliders may go a little beyond the observed range (10% of it on each
% side), but a molecule never below zero.
sliderMargin = 0.10;
thresholds = [0.5 0.9];
chi2Cut = chi2inv(0.99, nMolecules);

xMin = min(wine.X);
xMax = max(wine.X);
xSpan = xMax - xMin;

%% model.json

features = struct('key', wine.keys, 'name', wine.names, 'unit', wine.units);
for iMol = 1:nMolecules
    features(iMol).mean = model.xMean(iMol);
    features(iMol).sd = model.xStd(iMol);
    features(iMol).min = xMin(iMol);
    features(iMol).max = xMax(iMol);
    features(iMol).sliderMin = max(0, xMin(iMol) - sliderMargin * xSpan(iMol));
    features(iMol).sliderMax = xMax(iMol) + sliderMargin * xSpan(iMol);
end

% Controls. A dial's value is the wine's score on its direction, in
% standard deviations: setting it to s moves its molecules to
% z = z0 + (s - s0) * direction, where s0 is the starting wine's score. A
% single-molecule slider's value is the molecule's raw amount.
observed = model.controlValues(model.Z);
controls = struct('key', {model.controls.key}, 'name', {model.controls.name}, ...
    'type', {model.controls.type});
for iCtrl = 1:numel(controls)
    c = model.controls(iCtrl);
    controls(iCtrl).molecules = wine.keys(c.idx);
    controls(iCtrl).direction = num2cell(c.direction);   % always a JSON list
    controls(iCtrl).min = min(observed(:,iCtrl));
    controls(iCtrl).max = max(observed(:,iCtrl));
    if strcmp(c.type, 'dial')
        span = controls(iCtrl).max - controls(iCtrl).min;
        controls(iCtrl).sliderMin = controls(iCtrl).min - sliderMargin * span;
        controls(iCtrl).sliderMax = controls(iCtrl).max + sliderMargin * span;
    else
        controls(iCtrl).sliderMin = features(c.idx).sliderMin;
        controls(iCtrl).sliderMax = features(c.idx).sliderMax;
    end
end

% Each cultivar starts the widget from its median wine.
medians = zeros(nCultivars, nMolecules);
cultivars = struct('id', num2cell(1:nCultivars), 'name', wine.cultivarNames);
for k = 1:nCultivars
    medians(k,:) = median(wine.X(wine.cultivar == k,:));
    cultivars(k).prior = model.prior(k);
    cultivars(k).meanZ = model.classMeans(k,:);
    cultivars(k).W = model.W(k,:);
    cultivars(k).b = model.b(k);
    cultivars(k).centroidLD = model.centroidsLD(k,:);
    cultivars(k).startRaw = medians(k,:);
    cultivars(k).startControls = model.controlValues(model.standardize(medians(k,:)));
end

modelJson = struct( ...
    'features', features, ...
    'controls', controls, ...
    'cultivars', cultivars, ...
    'pooledCovariance', model.Sigma, ...
    'pooledPrecision', inv(model.Sigma), ...
    'ldProjection', model.V, ...
    'plausibility', struct('df', nMolecules, 'chi2Quantile99', chi2Cut));
writeJson(fullfile(outDir, 'model.json'), modelJson);

%% wines.json

wineLD = model.toLD(model.Z);
wines = struct('row', num2cell(1:numel(wine.cultivar))', 'cultivar', num2cell(wine.cultivar));
for iWine = 1:numel(wines)
    wines(iWine).values = wine.X(iWine,:);
    wines(iWine).ld = wineLD(iWine,:);
end
writeJson(fullfile(outDir, 'wines.json'), struct('features', {wine.keys}, 'wines', wines));

%% recipes.json
% Only the realistic recipe is a slider setting the reader can reproduce;
% naive and sparse move molecules freely, so their controlsEnd is just
% where the sliders would read, not how the recipe was built.

kinds = {'L2', 'naive'; 'L1', 'sparse'; 'real', 'realistic'};
pairs = struct('origin', {}, 'target', {}, 'startRaw', {}, 'controlsStart', {}, 'recipes', {});
for origin = 1:nCultivars
    z0 = model.standardize(medians(origin,:));
    for target = setdiff(1:nCultivars, origin)
        recipes = struct('threshold', {}, 'kind', {}, 'feasible', {}, 'deltaZ', {}, ...
            'endRaw', {}, 'changed', {}, 'controlsEnd', {}, 'posterior', {}, 'l2Size', {}, ...
            'mahalanobisCost', {}, 'plausibilityD2', {}, 'nearestCultivar', {}, 'implausible', {});
        for pTarget = thresholds
            for iKind = 1:size(kinds,1)
                [delta, ~, ok] = solveRecipe(kinds{iKind,1}, z0, model, target, pTarget);
                zEnd = z0 + delta;
                [d2, kNear] = model.nearestMahal2(zEnd);
                recipes(end+1) = struct( ...
                    'threshold', pTarget, ...
                    'kind', kinds{iKind,2}, ...
                    'feasible', ok, ...
                    'deltaZ', delta, ...
                    'endRaw', model.toRaw(zEnd), ...
                    'changed', {wine.keys(abs(delta) > 1e-6)}, ...
                    'controlsEnd', model.controlValues(zEnd), ...
                    'posterior', model.posterior(zEnd), ...
                    'l2Size', norm(delta), ...
                    'mahalanobisCost', sqrt(delta / model.Sigma * delta'), ...
                    'plausibilityD2', d2, ...
                    'nearestCultivar', kNear, ...
                    'implausible', d2 > chi2Cut); %#ok<SAGROW>
                fprintf('%-10s -> %-10s  P>=%.1f  %-9s  feasible=%d  changed=%2d  P(target)=%.3f  d2=%5.1f\n', ...
                    wine.cultivarNames{origin}, wine.cultivarNames{target}, pTarget, kinds{iKind,2}, ...
                    ok, sum(abs(delta) > 1e-6), recipes(end).posterior(target), d2);
            end
        end
        pairs(end+1) = struct('origin', origin, 'target', target, 'startRaw', medians(origin,:), ...
            'controlsStart', model.controlValues(z0), 'recipes', recipes); %#ok<SAGROW>
    end
end
writeJson(fullfile(outDir, 'recipes.json'), struct('thresholds', thresholds, 'pairs', pairs));

%% figures.json
% Chapter 1: Pearson correlations, the molecule tree and the dendrogram
% order. In the tree, ids 1-13 are the molecules (in features order) and
% id 13+i is the cluster formed by merge i; height is 1 - |r|.
% Chapter 2: leave-one-out and k-means results, and how strongly each
% molecule moves with each axis of the map (structure correlations).

[~, tree, ~, R, order] = findDials(wine.X, wine.dialMinR);
merges = struct('left', num2cell(tree(:,1)), 'right', num2cell(tree(:,2)), ...
    'height', num2cell(tree(:,3)));

v = validateModel(model, wine);
misclassified = struct('row', num2cell(v.misclassified), ...
    'cultivar', num2cell(wine.cultivar(v.misclassified)), ...
    'predicted', num2cell(v.looPredicted(v.misclassified)));

figuresJson = struct( ...
    'correlation', struct('r', R, 'order', {wine.keys(order)}, ...
        'dialMinR', wine.dialMinR, 'merges', merges), ...
    'validation', struct('looAccuracy', v.looAccuracy, 'misclassified', misclassified, ...
        'kmeans', struct('kRange', v.kRange, 'meanSilhouette', v.meanSilhouette, ...
            'k', v.kBest, 'agreement', v.kmeansAgreement, 'ari', v.kmeansARI)), ...
    'axes', struct('structCorr', model.structCorr, 'ldShare', model.ldShare));
writeJson(fullfile(outDir, 'figures.json'), figuresJson);

%% LOCAL FUNCTIONS

function writeJson(file, data)
fid = fopen(file, 'w', 'n', 'UTF-8');
fwrite(fid, jsonencode(data, 'PrettyPrint', true), 'char');
fclose(fid);
fprintf('Wrote %s\n', file);
end
