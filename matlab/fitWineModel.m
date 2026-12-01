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
%                 centroidsLD; ldShare (share of between-class variance)
%   Phenolic dial: phenolicDir, the joint direction of the phenolic block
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

%% Phenolic dial
% The joint direction of the phenolic block is the first principal
% component of its 4 standardized molecules, signed so that turning the
% dial up raises all four.

[eigVecs, eigValsPhen] = eig(corr(X(:, wine.phenolicIdx)));
[topVal, top] = max(diag(eigValsPhen));
phenolicDir = eigVecs(:, top);
model.phenolicDir = phenolicDir * sign(sum(phenolicDir));
model.phenolicShare = topVal / numel(wine.phenolicIdx);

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

function [d2Min, kMin] = nearestMean(z, classMeans, Sigma)
d2 = zeros(size(z,1), size(classMeans,1));
for k = 1:size(classMeans,1)
    dz = z - classMeans(k,:);
    d2(:,k) = sum((dz / Sigma) .* dz, 2);
end
[d2Min, kMin] = min(d2, [], 2);
end
