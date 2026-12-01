function v = validateModel(model, wine)
% VALIDATEMODEL  How well the map separates the cultivars, checked two
% ways.
%
%   Leave-one-out: each wine is classified by a model that never saw it.
%     v.looPredicted, v.looAccuracy, v.misclassified (rows)
%
%   k-means on the 13 standardized molecules, without the labels. The
%   number of clusters is the one with the highest mean silhouette.
%   Agreement with the cultivars uses the best one-to-one matching of
%   clusters to cultivars, and the adjusted Rand index (1 = identical
%   groupings, 0 = chance). Seeded, so the result is reproducible.
%     v.kRange, v.meanSilhouette, v.kBest, v.kmeansAgreement, v.kmeansARI
%     (agreement and ARI are NaN unless k-means finds three clusters)

looMdl = fitcdiscr(model.Z, wine.cultivar, 'DiscrimType', 'linear', ...
    'Prior', 'empirical', 'Leaveout', 'on');
v.looPredicted = kfoldPredict(looMdl);
v.looAccuracy = mean(v.looPredicted == wine.cultivar);
v.misclassified = find(v.looPredicted ~= wine.cultivar);

rng(0)
v.kRange = 2:8;
v.meanSilhouette = zeros(size(v.kRange));
clusterIds = zeros(numel(wine.cultivar), numel(v.kRange));
for iK = 1:numel(v.kRange)
    clusterIds(:,iK) = kmeans(model.Z, v.kRange(iK), 'Replicates', 20);
    v.meanSilhouette(iK) = mean(silhouette(model.Z, clusterIds(:,iK)));
end
[~, best] = max(v.meanSilhouette);
v.kBest = v.kRange(best);

v.kmeansAgreement = NaN;
v.kmeansARI = NaN;
if v.kBest == 3
    idx = clusterIds(:,best);
    matchings = perms(1:3);
    agreement = arrayfun(@(m) mean(matchings(m, idx)' == wine.cultivar), 1:size(matchings,1));
    v.kmeansAgreement = max(agreement);
    v.kmeansARI = adjustedRandIndex(wine.cultivar, idx);
end
end

function ari = adjustedRandIndex(a, b)
% Adjusted Rand index between two groupings, from their contingency table.
pairs = @(n) n .* (n - 1) / 2;
table = crosstab(a, b);
sumCells = sum(pairs(table(:)));
sumRows = sum(pairs(sum(table, 2)));
sumCols = sum(pairs(sum(table, 1)));
expected = sumRows * sumCols / pairs(numel(a));
ari = (sumCells - expected) / ((sumRows + sumCols) / 2 - expected);
end
