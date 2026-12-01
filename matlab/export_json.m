%% EXPORT JSON
% Writes the three files the widget reads, in data/:
%   model.json    everything needed to classify a wine in the browser:
%                 scaler, class scores, map projection, phenolic block,
%                 slider ranges, starting wines, plausibility cutoff
%   wines.json    the 178 wines: raw values, cultivar, position on the map
%   recipes.json  for every origin -> target pair of cultivars, the naive,
%                 sparse and realistic recipes at P(target) >= 0.5 and 0.9
%
% All model quantities are in standardized units (z = (x - mean) ./ sd,
% with the sample standard deviation, n - 1). Vectors follow the order of
% model.features. Cultivars are numbered 1-3 as in the data.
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
% side), but never below zero: no molecule can have a negative amount.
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
end

% The phenolic slider moves its four molecules together along the block's
% joint direction; its value is the block score in standardized units.
dialScores = model.Z(:,wine.phenolicIdx) * model.phenolicDir;
dialSpan = max(dialScores) - min(dialScores);
phenolicBlock = struct( ...
    'keys', {wine.keys(wine.phenolicIdx)}, ...
    'direction', model.phenolicDir', ...
    'scoreMin', min(dialScores), ...
    'scoreMax', max(dialScores), ...
    'sliderMin', min(dialScores) - sliderMargin * dialSpan, ...
    'sliderMax', max(dialScores) + sliderMargin * dialSpan);

modelJson = struct( ...
    'features', features, ...
    'cultivars', cultivars, ...
    'pooledCovariance', model.Sigma, ...
    'ldProjection', model.V, ...
    'phenolicBlock', phenolicBlock, ...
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

kinds = {'L2', 'naive'; 'L1', 'sparse'; 'real', 'realistic'};
pairs = struct('origin', {}, 'target', {}, 'startRaw', {}, 'recipes', {});
for origin = 1:nCultivars
    z0 = model.standardize(medians(origin,:));
    for target = setdiff(1:nCultivars, origin)
        recipes = struct('threshold', {}, 'kind', {}, 'feasible', {}, 'deltaZ', {}, ...
            'endRaw', {}, 'changed', {}, 'posterior', {}, 'l2Size', {}, ...
            'mahalanobisCost', {}, 'plausibilityD2', {}, 'nearestCultivar', {}, 'implausible', {});
        for pTarget = thresholds
            for iKind = 1:size(kinds,1)
                [delta, ~, ok] = solveRecipe(kinds{iKind,1}, z0, model, target, pTarget, wine.phenolicIdx);
                zEnd = z0 + delta;
                [d2, kNear] = model.nearestMahal2(zEnd);
                recipes(end+1) = struct( ...
                    'threshold', pTarget, ...
                    'kind', kinds{iKind,2}, ...
                    'feasible', ok, ...
                    'deltaZ', delta, ...
                    'endRaw', model.toRaw(zEnd), ...
                    'changed', {wine.keys(abs(delta) > 1e-6)}, ...
                    'posterior', model.posterior(zEnd), ...
                    'l2Size', norm(delta), ...
                    'mahalanobisCost', sqrt(delta / model.Sigma * delta'), ...
                    'plausibilityD2', d2, ...
                    'nearestCultivar', kNear, ...
                    'implausible', d2 > chi2Cut); %#ok<SAGROW>
                fprintf('%s -> %s  P>=%.1f  %-9s  feasible=%d  changed=%2d  P(target)=%.3f  d2=%5.1f\n', ...
                    wine.cultivarNames{origin}, wine.cultivarNames{target}, pTarget, kinds{iKind,2}, ...
                    ok, sum(abs(delta) > 1e-6), recipes(end).posterior(target), d2);
            end
        end
        pairs(end+1) = struct('origin', origin, 'target', target, ...
            'startRaw', medians(origin,:), 'recipes', recipes); %#ok<SAGROW>
    end
end
writeJson(fullfile(outDir, 'recipes.json'), struct('thresholds', thresholds, 'pairs', pairs));

%% LOCAL FUNCTIONS

function writeJson(file, data)
fid = fopen(file, 'w', 'n', 'UTF-8');
fwrite(fid, jsonencode(data, 'PrettyPrint', true), 'char');
fclose(fid);
fprintf('Wrote %s\n', file);
end
