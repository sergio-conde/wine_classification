%% CHAPTER 1 - THE DIALS
% Thirteen molecules describe each wine, but some can't be turned one at a
% time: they rise and fall together. This chapter finds those groups with
% a Pearson correlation matrix and a hierarchical clustering of the
% molecules.
%
% Requires the Statistics and Machine Learning Toolbox.

clear; clc

wine = loadWine();
names = wine.names;
nMolecules = numel(names);

%% CORRELATION
% Pearson correlation between every pair of molecules, across the 178
% wines.

R = corr(wine.X);

%% HIERARCHICAL CLUSTERING OF THE MOLECULES
% Two molecules are close when they are strongly correlated, whatever the
% sign: distance = 1 - |r|. Groups are merged with average linkage, and
% the tree is cut in the middle of its largest gap between successive merge
% heights, the point where joining groups stops being cheap.

D = 1 - abs(R);
D(1:nMolecules+1:end) = 0;
tree = linkage(squareform(D), 'average');

heights = tree(:,3);
[~, iGap] = max(diff(heights));
cutHeight = mean(heights(iGap:iGap+1));
groups = cluster(tree, 'Cutoff', cutHeight, 'Criterion', 'distance');

fprintf('Cut at distance %.3f (|r| = %.2f)\n', cutHeight, 1 - cutHeight);
for g = unique(groups)'
    members = find(groups == g);
    if numel(members) > 1
        within = abs(R(members, members));
        within = within(triu(true(numel(members)), 1));
        fprintf('Group: %s  (|r| from %.2f to %.2f)\n', strjoin(names(members), ', '), min(within), max(within));
    end
end

phenolicGroup = unique(groups(wine.phenolicIdx));
isBlock = isscalar(phenolicGroup) && isequal(find(groups == phenolicGroup)', wine.phenolicIdx);
fprintf('The phenolic block (%s) is exactly one group: %s\n', ...
    strjoin(names(wine.phenolicIdx), ', '), mat2str(isBlock));

%% THE BLOCK INSIDE EACH CULTIVAR
% The block moves together across the 178 wines, largely because the
% cultivars differ in their whole phenolic profile. Inside a single
% cultivar the correlations are much weaker.

blockPairs = nchoosek(wine.phenolicIdx, 2);
fprintf('\n%-38s %6s', 'Pair', 'All');
fprintf(' %11s', wine.cultivarNames{:});
fprintf('\n');
for iPair = 1:size(blockPairs,1)
    pair = blockPairs(iPair,:);
    fprintf('%-38s %6.2f', strjoin(names(pair), ' - '), R(pair(1), pair(2)));
    for k = 1:numel(wine.cultivarNames)
        Rk = corr(wine.X(wine.cultivar == k, pair));
        fprintf(' %11.2f', Rk(1,2));
    end
    fprintf('\n');
end

%% FIGURES

figure('Name', 'Ch1 - dendrogram of the molecules');
[~, ~, leafOrder] = dendrogram(tree, 0, 'Labels', names, 'Orientation', 'left', ...
    'ColorThreshold', cutHeight);
xline(cutHeight, 'k:');
box off
xlabel('Distance (1 - |r|)')
title('Ch1: molecules that move together')

% Heatmap in dendrogram order, so the phenolic block sits as one square.
figure('Name', 'Ch1 - correlation heatmap');
order = fliplr(leafOrder);
imagesc(R(order, order)); hold on
clim([-1 1]); colormap(gca, divergingMap(256)); axis square
cb = colorbar; cb.Label.String = 'Pearson r';
set(gca, 'XTick', 1:nMolecules, 'XTickLabel', names(order), 'XTickLabelRotation', 45, ...
    'YTick', 1:nMolecules, 'YTickLabel', names(order), 'TickLength', [0 0])
blockPos = sort(find(ismember(order, wine.phenolicIdx)));
if all(diff(blockPos) == 1)
    rectangle('Position', [blockPos(1)-0.5, blockPos(1)-0.5, numel(blockPos), numel(blockPos)], ...
        'EdgeColor', 'k', 'LineWidth', 2.5)
else
    warning('The phenolic block is not contiguous in the dendrogram order.');
end
hold off
title('Ch1: correlation between molecules, phenolic block outlined')

%% LOCAL FUNCTIONS

function map = divergingMap(n)
% Blue - white - red colormap for correlations from -1 to 1.
blue = [0.13 0.40 0.67];
red = [0.70 0.09 0.17];
half = floor(n/2);
t = linspace(0, 1, half)';
map = [blue + t .* (1 - blue); 1 - t .* (1 - red)];
end
