%% CHAPTER 2 - THE MAP
% Can chemistry alone tell the three cultivars apart? A linear
% discriminant model (LDA) on the 13 standardized molecules draws three
% territories on a two-axis map, the same map the reader plays on in
% chapter 3. k-means, which never sees the labels, serves as an
% independent check that the territories are real (see validateModel).
%
% Requires the Statistics and Machine Learning Toolbox.

clear; clc

wine = loadWine();
model = fitWineModel(wine);
names = wine.names;
nMolecules = numel(names);
cultivarNames = wine.cultivarNames;

%% THE MODEL
% fitWineModel builds the class scores by hand (they are exported to the
% widget), so they must give the same probabilities as MATLAB's predict,
% and the 2D map must give the same probabilities as the full model.

[~, postFit] = predict(model.lda, model.Z);
fprintf('Max |posterior(by hand) - predict|: %.2e\n', ...
    max(abs(model.posterior(model.Z) - postFit), [], 'all'));
wineLD = model.toLD(model.Z);
fprintf('Max |posterior(LD map) - posterior(13D)|: %.2e\n', ...
    max(abs(model.posteriorLD(wineLD) - postFit), [], 'all'));

%% HOW WELL THE MAP SEPARATES THE CULTIVARS
% Leave-one-out accuracy, plus k-means as a check that never sees the
% labels (see validateModel).

v = validateModel(model, wine);
wrong = v.misclassified;
fprintf('\nLeave-one-out accuracy: %.2f%% (%d of %d wines misclassified)\n', ...
    100 * v.looAccuracy, numel(wrong), numel(wine.cultivar));
for iRow = wrong'
    fprintf('   row %d: %s classified as %s\n', iRow, cultivarNames{wine.cultivar(iRow)}, cultivarNames{v.looPredicted(iRow)});
end
fprintf('k-means: best k = %d (mean silhouette %s for k = %s)\n', v.kBest, ...
    mat2str(round(v.meanSilhouette, 3)), mat2str(v.kRange));
fprintf('k-means agrees with the cultivars for %.1f%% of the wines (ARI %.3f)\n', ...
    100 * v.kmeansAgreement, v.kmeansARI);

% On the map, the Euclidean distance between centroids equals the
% Mahalanobis distance between cultivar means.
fprintf('\nMahalanobis distance between cultivar means:\n');
pairs = nchoosek(1:3, 2);
for iPair = 1:size(pairs,1)
    p = pairs(iPair,:);
    fprintf('   %s - %s = %.2f\n', cultivarNames{p(1)}, cultivarNames{p(2)}, ...
        norm(diff(model.centroidsLD(p,:))));
end

%% WHAT THE TWO AXES ARE MADE OF
% Structure correlations: how strongly each molecule moves with each axis
% across the 178 wines. Standardized coefficients: the unique
% contribution of each molecule (weights scaled by the pooled within-class
% standard deviation).

structCorr = model.structCorr;
stdCoeffs = model.V .* sqrt(diag(model.Sigma));
fprintf('\nLD1 / LD2 share of the separation between cultivars: %.1f%% / %.1f%%\n', 100 * model.ldShare);
fprintf('%-22s %9s %9s   %9s %9s\n', 'Molecule', 'corr LD1', 'corr LD2', 'coef LD1', 'coef LD2');
for iMol = 1:nMolecules
    fprintf('%-22s %9.2f %9.2f   %9.2f %9.2f\n', names{iMol}, structCorr(iMol,:), stdCoeffs(iMol,:));
end
% The widget's controls: the dials from chapter 1, plus every molecule
% outside the dials that closely follows an axis of the map: |structure
% correlation| >= wine.sliderMinAxisCorr.
fprintf('\nWidget controls (single molecules need |corr| >= %.1f with LD1 or LD2):\n', wine.sliderMinAxisCorr);
for c = model.controls
    fprintf('   %-9s %s\n', c.type, c.name);
end

% Following an axis is not the same as pushing the wine along it. The rule
% above asks whether a molecule changes along the map in real wines; the
% push is how far the map position moves when that molecule alone goes
% through its whole observed range, which depends on the model's weights.
% Ash and its alcalinity push almost as much as color intensity, but in
% real wines they rise together and partly cancel out.
isDial = strcmp({model.controls.type}, 'dial');
loose = setdiff(1:nMolecules, [model.controls(isDial).idx]);
push = vecnorm(model.V, 2, 2)' .* range(model.Z);
fprintf('\nMolecules outside the dials: following an axis vs pushing the wine\n');
fprintf('%-22s %12s %16s\n', 'Molecule', 'max |corr|', 'push (map units)');
for iMol = loose
    fprintf('%-22s %12.2f %16.1f\n', names{iMol}, max(abs(structCorr(iMol,:))), push(iMol));
end

axisLabels = cell(1, 2);
for iAxis = 1:2
    [~, top] = sort(abs(structCorr(:,iAxis)), 'descend');
    axisLabels{iAxis} = sprintf('LD%d (%s)', iAxis, strjoin(names(top(1:3)), ', '));
end

%% FIGURES

figure('Name', 'Ch2 - the LDA map');
drawLDMap(model, wine);
plot(model.centroidsLD(:,1), model.centroidsLD(:,2), 'k+', 'MarkerSize', 14, 'LineWidth', 2, ...
    'DisplayName', 'Cultivar centroids')
plot(wineLD(wrong,1), wineLD(wrong,2), 'ko', 'MarkerSize', 10, 'LineWidth', 1.5, ...
    'DisplayName', 'Misclassified (leave-one-out)')
xlabel(axisLabels{1}); ylabel(axisLabels{2})
title(sprintf('Ch2: three territories, %.2f%% leave-one-out accuracy', 100 * v.looAccuracy))

figure('Name', 'Ch2 - what LD1 and LD2 are made of');
barh(structCorr)
set(gca, 'YTick', 1:nMolecules, 'YTickLabel', names, 'YDir', 'reverse', 'Box', 'off')
xlabel('Correlation with the axis'); legend('LD1', 'LD2', 'Location', 'best')
title('Ch2: what each axis of the map is made of')
