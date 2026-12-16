%% CHAPTER 1, SUPPLEMENT - WHY THE TREE IS CUT AT |r| = 0.5
% The dials of chapter 1 depend on where the dendrogram is cut. This script
% holds the checks behind that choice. It feeds no other script: the cut
% itself is wine.dialMinR.
%
%   1. Gaps:         where the tree has room for a natural cut
%   2. Resampling:   how often the same dials come back
%   3. Silhouette:   whether an automatic rule finds a better cut
%   4. Within:       what is left of the dials inside the cultivars
%
% In short: 0.5 is a convention (moderate correlation) that falls inside
% one of the three widest gaps of the tree. It is a reasonable choice, not
% something the tree dictates.
%
% Requires the Statistics and Machine Learning Toolbox.

clear; clc

nResamples = 2000;
nGapsShown = 4;
rng(1)  % same resamples on every run

wine = loadWine();
names = wine.names;
nMolecules = numel(names);
nCultivars = numel(wine.cultivarNames);

[dials, tree, cutHeight, R] = findDials(wine.X, wine.dialMinR);

%% 1. GAPS
% A gap is the distance between two consecutive merges. A cut anywhere
% inside it gives the same groups, so a wide gap is a natural place to cut.
% The widest one leaves a single pair, total phenols and flavanoids, which
% is close to a redundancy: flavanoids are a class of phenols.

heights = tree(:,3);
[gaps, byWidth] = sort(diff(heights), 'descend');

fprintf('Widest gaps of the tree (the dials use |r| = %.2f)\n', wine.dialMinR);
for iGap = 1:nGapsShown
    edges = heights(byWidth(iGap) + [0 1]);
    groups = findDials(wine.X, 1 - mean(edges));
    fprintf('   %.3f  |r| %.2f to %.2f  %s\n', gaps(iGap), 1 - edges(1), 1 - edges(2), ...
        groupLabel(groups, names));
end

%% 2. RESAMPLING
% Bootstrap of the wines, with replacement within each cultivar so that the
% three keep their size. Each resample gets its own tree, cut in two ways:
% at the fixed threshold and in the middle of its widest gap.

dialFound = false(nResamples, numel(dials));
exactSet = false(nResamples, 1);
widestGapLabel = strings(nResamples, 1);
for iBoot = 1:nResamples
    rows = zeros(size(wine.cultivar));
    for k = 1:nCultivars
        members = find(wine.cultivar == k);
        rows(members) = members(randi(numel(members), numel(members), 1));
    end
    Xb = wine.X(rows,:);

    [groups, treeB] = findDials(Xb, wine.dialMinR);
    for iDial = 1:numel(dials)
        dialFound(iBoot, iDial) = any(cellfun(@(g) isequal(g, dials{iDial}), groups));
    end
    exactSet(iBoot) = all(dialFound(iBoot,:)) && numel(groups) == numel(dials);

    [~, iWidest] = max(diff(treeB(:,3)));
    widestGapCut = mean(treeB(iWidest + [0 1], 3));
    widestGapLabel(iBoot) = groupLabel(findDials(Xb, 1 - widestGapCut), names);
end

fprintf('\nResampling the wines %d times, cut at |r| = %.2f\n', nResamples, wine.dialMinR);
for iDial = 1:numel(dials)
    fprintf('   %3.0f%%  %s\n', 100 * mean(dialFound(:,iDial)), groupLabel(dials(iDial), names));
end
fprintf('   %3.0f%%  all of them, with no extra group\n', 100 * mean(exactSet));

[labels, ~, id] = unique(widestGapLabel);
[counts, byCount] = sort(accumarray(id, 1), 'descend');
fprintf('Same resamples, cut at the widest gap (most common results)\n');
for i = 1:min(3, numel(labels))
    fprintf('   %3.0f%%  %s\n', 100 * counts(i) / nResamples, labels(byCount(i)));
end

%% 3. SILHOUETTE
% Mean silhouette for every number of groups, with the distance of the
% tree. A molecule alone in its group counts as 0: MATLAB gives it a 1,
% which would reward leaving every molecule on its own.

D = 1 - abs(R);
D(1:nMolecules+1:end) = 0;
nGroups = 2:nMolecules-2;
meanSilhouette = zeros(size(nGroups));
for i = 1:numel(nGroups)
    labelOf = cluster(tree, 'MaxClust', nGroups(i));
    s = silhouette([], labelOf, squareform(D));
    groupSize = accumarray(labelOf, 1);
    s(groupSize(labelOf) == 1) = 0;
    meanSilhouette(i) = mean(s);
end

fprintf('\nMean silhouette by number of groups (single molecules count as groups)\n');
fprintf('   %2d groups: %.3f\n', [nGroups; meanSilhouette]);

%% 4. WITHIN THE CULTIVARS
% Each wine minus the mean of its cultivar: what remains is how the
% molecules move together between wines of the same cultivar. The dials are
% mostly a difference between cultivars.

Xwithin = wine.X;
for k = 1:nCultivars
    members = wine.cultivar == k;
    Xwithin(members,:) = Xwithin(members,:) - mean(Xwithin(members,:));
end
[withinGroups, ~, ~, Rwithin] = findDials(Xwithin, wine.dialMinR);

fprintf('\n%-38s %6s %7s\n', 'Pair', 'All', 'Within');
for iDial = 1:numel(dials)
    pairs = nchoosek(dials{iDial}, 2);
    for iPair = 1:size(pairs,1)
        p = pairs(iPair,:);
        fprintf('%-38s %6.2f %7.2f\n', strjoin(names(p), ' - '), R(p(1),p(2)), Rwithin(p(1),p(2)));
    end
end
fprintf('Groups left within the cultivars at |r| = %.2f: %s\n', wine.dialMinR, ...
    groupLabel(withinGroups, names));

%% FIGURE
% The three widest gaps, shaded. The one that holds the cut is in orange.

nShaded = 3;
orange = [0.75 0.35 0];
figure('Name', 'Ch1 - where to cut the dendrogram', 'Color', 'w', 'Position', [100 100 1000 640]);
branches = dendrogram(tree, 0, 'Labels', names, 'Orientation', 'left');
set(branches, 'Color', [0.2 0.2 0.2], 'LineWidth', 1.5)
hold on
yLimits = ylim + [0 1.3];  % room for the gap labels
ylim(yLimits); xlim([0.05 0.85])
for iGap = 1:nShaded
    edges = heights(byWidth(iGap) + [0 1]);
    if edges(1) < cutHeight && cutHeight < edges(2)
        shade = [0.97 0.84 0.67];
    else
        shade = [0.78 0.78 0.78] + 0.07 * (iGap - 1);
    end
    band = patch(edges([1 2 2 1]), yLimits([1 1 2 2]), shade, 'EdgeColor', 'none');
    uistack(band, 'bottom')
    text(mean(edges), yLimits(2) - 0.35, sprintf('gap %.3f', gaps(iGap)), ...
        'HorizontalAlignment', 'center')
end
plot([cutHeight cutHeight], yLimits - [0 0.75], '--', 'Color', orange, 'LineWidth', 2)
text(cutHeight + 0.01, yLimits(1) + 0.25, sprintf('|r| = %.1f', wine.dialMinR), ...
    'Rotation', 90, 'Color', orange, 'VerticalAlignment', 'bottom')
hold off
box off
set(gca, 'TickDir', 'out')
xlabel('Distance (1 - |r|)')
title('Ch1: the cut falls inside one of the three widest gaps')

%% LOCAL FUNCTIONS

function label = groupLabel(groups, names)
% '{A, B} {C, D}' for a cell array of molecule indices.
label = strjoin(cellfun(@(g) ['{' strjoin(names(g), ', ') '}'], groups, 'UniformOutput', false), ' ');
if isempty(label), label = '(no groups)'; end
end
