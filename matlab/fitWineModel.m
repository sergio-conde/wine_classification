function model = fitWineModel(wine)
% FITWINEMODEL  The linear discriminant model (LDA) behind the map, the
% heist and the widget.
%
% Everything lives in standardized units (z-scores): a change of 1 means
% one standard deviation of that molecule.
%
%   Scaler:       xMean, xStd; standardize(x) and toRaw(z) convert units
%   Classifier:   classMeans, Sigma (pooled within-class covariance),
%                 prior, and linear class scores s = z*W' + b';
%                 posterior(z) gives the cultivar probabilities
%   Map:          V (13 x 2) projects onto LD1-LD2, toLD(z) = z*V;
%                 centroidsLD; ldShare (share of between-class variance);
%                 structCorr, how strongly each molecule moves with each
%                 axis
%   Controls:     the widget's sliders. dials (groups of molecules that
%                 move together, each along its joint direction) plus
%                 single molecules that closely follow an axis of the map.
%                 controlMatrix (13 x nControls) turns control moves into
%                 molecule moves; controlValues(z) reads the slider
%                 positions of a wine
%   Plausibility: mahal2(z, mu) and nearestMahal2(z)

X = wine.X;
cultivar = wine.cultivar;

model.xMean = mean(X);
model.xStd = std(X);
model.standardize = @(x) (x - model.xMean) ./ model.xStd;
model.toRaw = @(z) z .* model.xStd + model.xMean;
Z = model.standardize(X);
model.Z = Z;
model.zMin = min(Z);
model.zMax = max(Z);

%% Classifier
% Each cultivar k gets a linear score s_k(z) = W(k,:)*z' + b(k), built
% from the class means, the pooled within-class covariance and the class
% priors (their frequencies in the data). Probabilities are the softmax of
% the scores.

model.lda = fitcdiscr(Z, cultivar, 'DiscrimType', 'linear', 'Prior', 'empirical');
model.classMeans = model.lda.Mu;
model.Sigma = model.lda.Sigma;
model.prior = model.lda.Prior(:);
model.W = model.classMeans / model.Sigma;
model.b = -0.5 * sum(model.W .* model.classMeans, 2) + log(model.prior);
W = model.W;
b = model.b;
model.posterior = @(z) softmaxRows(z * W' + b');

%% LD1-LD2 map
% The two discriminant axes solve B v = lambda Sigma v (B: between-class
% scatter), scaled so the within-class spread is 1 in every direction.
% With three cultivars LDA has exactly two discriminants, so the 2D map
% holds everything the classifier uses: nearest centroid on the map,
% adjusted by the log prior, gives the same probabilities as the full
% model.

nPerClass = accumarray(cultivar, 1);
Sb = model.classMeans' * diag(nPerClass) * model.classMeans;
[V, D] = eig(Sb, model.Sigma, 'chol');
[eigVals, order] = sort(diag(D), 'descend');
V = V(:, order(1:2));
V = V ./ sqrt(sum(V .* (model.Sigma * V), 1));

% Eigenvector signs are arbitrary; fix them so cultivar 1 sits to the
% right of cultivar 3 on LD1 and cultivar 2 sits on top on LD2.
centroidsLD = model.classMeans * V;
if centroidsLD(1,1) < centroidsLD(3,1), V(:,1) = -V(:,1); end
if centroidsLD(2,2) < mean(centroidsLD([1 3],2)), V(:,2) = -V(:,2); end

model.V = V;
model.toLD = @(z) z * V;
model.centroidsLD = model.classMeans * V;
model.ldShare = eigVals(1:2)' / sum(eigVals(1:2));
centroids = model.centroidsLD;
prior = model.prior;
model.posteriorLD = @(l) softmaxRows(-0.5 * ((l(:,1) - centroids(:,1)').^2 + ...
    (l(:,2) - centroids(:,2)').^2) + log(prior)');

model.structCorr = corr(Z, model.toLD(Z));

%% Controls: dials and single-molecule sliders
% A dial is a group of molecules that rise and fall together (see
% findDials and chapter 1). It moves its molecules along their joint
% direction: the first principal component of the group's standardized
% molecules, signed so that turning the dial up raises the group's first
% molecule. A dial's position is the wine's score on that direction, in
% standard deviations.
%
% A molecule outside every dial gets its own slider only if it closely
% follows an axis of the map (|structure correlation| >= sliderMinAxisCorr);
% the rest stay at the starting wine's values.

nMolecules = size(X, 2);
groups = findDials(X, wine.dialMinR);
controls = struct('key', {}, 'name', {}, 'type', {}, 'idx', {}, 'direction', {}, 'share', {});
for iGroup = 1:numel(groups)
    idx = groups{iGroup};
    [eigVecs, eigValsGroup] = eig(corr(X(:, idx)));
    [topVal, top] = max(diag(eigValsGroup));
    direction = eigVecs(:, top)';
    direction = direction * sign(direction(1));
    if numel(idx) > 2 && ismember('flavanoids', wine.keys(idx))
        key = 'phenolic';
        name = 'Phenolic block';
    else
        key = strjoin(wine.keys(idx), '_');
        % 'Alcohol & proline': only the first word keeps its capital
        % (names like OD280/OD315 stay as they are).
        rest = regexprep(wine.names(idx(2:end)), '^([A-Z])(?=[a-z])', '${lower($1)}');
        name = strjoin([wine.names(idx(1)), rest], ' & ');
    end
    controls(end+1) = struct('key', key, 'name', name, 'type', 'dial', 'idx', idx, ...
        'direction', direction, 'share', topVal / numel(idx)); %#ok<AGROW>
end

inDial = ismember(1:nMolecules, [groups{:}]);
followsAxis = max(abs(model.structCorr), [], 2)' >= wine.sliderMinAxisCorr;
for iMol = find(~inDial & followsAxis)
    controls(end+1) = struct('key', wine.keys{iMol}, 'name', wine.names{iMol}, ...
        'type', 'molecule', 'idx', iMol, 'direction', 1, 'share', 1); %#ok<AGROW>
end
model.controls = controls;

controlMatrix = zeros(nMolecules, numel(controls));
for iCtrl = 1:numel(controls)
    controlMatrix(controls(iCtrl).idx, iCtrl) = controls(iCtrl).direction;
end
model.controlMatrix = controlMatrix;
model.controlValues = @(z) readControls(z, controls, model.xMean, model.xStd);

%% Plausibility
% Squared Mahalanobis distance (pooled within-class covariance) from each
% row of z to mu, and to the nearest cultivar mean.

Sigma = model.Sigma;
classMeans = model.classMeans;
model.mahal2 = @(z, mu) sum(((z - mu) / Sigma) .* (z - mu), 2);
model.nearestMahal2 = @(z) nearestMean(z, classMeans, Sigma);
end

function p = softmaxRows(s)
% Row-wise softmax, shifted by the row maximum for numerical stability.
s = s - max(s, [], 2);
p = exp(s) ./ sum(exp(s), 2);
end

function values = readControls(z, controls, xMean, xStd)
% Slider positions of each row of z: a dial reads the wine's score on its
% direction (standard deviations); a single molecule reads its raw value.
values = zeros(size(z,1), numel(controls));
for iCtrl = 1:numel(controls)
    c = controls(iCtrl);
    if strcmp(c.type, 'dial')
        values(:,iCtrl) = z(:, c.idx) * c.direction';
    else
        values(:,iCtrl) = z(:, c.idx) * xStd(c.idx) + xMean(c.idx);
    end
end
end

function [d2Min, kMin] = nearestMean(z, classMeans, Sigma)
d2 = zeros(size(z,1), size(classMeans,1));
for k = 1:size(classMeans,1)
    dz = z - classMeans(k,:);
    d2(:,k) = sum((dz / Sigma) .* dz, 2);
end
[d2Min, kMin] = min(d2, [], 2);
end
