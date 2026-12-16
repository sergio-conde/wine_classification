%% CHAPTER 1 - THE DIALS
% Thirteen molecules describe each wine, but some can't be turned one at a
% time: they rise and fall together. This chapter finds those groups, the
% dials of the widget, with a Pearson correlation matrix and a hierarchical
% clustering of the molecules.
%
% Requires the Statistics and Machine Learning Toolbox.

clear; clc

wine = loadWine();
names = wine.names;
nMolecules = numel(names);

%% DIALS
% Two molecules are close when they are strongly correlated, whatever the
% sign: distance = 1 - |r|. Groups are merged with average linkage, and the
% tree is cut at |r| = 0.5 (wine.dialMinR): every group that survives the
% cut is a dial (see findDials). The checks behind that threshold are in
% ch1_threshold.

[groups, tree, cutHeight, R, order] = findDials(wine.X, wine.dialMinR);

fprintf('Tree cut at |r| = %.2f\n', 1 - cutHeight);
for iGroup = 1:numel(groups)
    members = groups{iGroup};
    within = abs(R(members, members));
    within = within(triu(true(numel(members)), 1));
    fprintf('Dial: %s  (|r| from %.2f to %.2f)\n', strjoin(names(members), ', '), min(within), max(within));
end

%% THE DIALS INSIDE EACH CULTIVAR
% The dials move together across the 178 wines, largely because the
% cultivars differ in their whole chemical profile. Inside a single
% cultivar the correlations are weaker.

fprintf('\n%-38s %6s', 'Pair', 'All');
fprintf(' %11s', wine.cultivarNames{:});
fprintf('\n');
for iGroup = 1:numel(groups)
    pairs = nchoosek(groups{iGroup}, 2);
    for iPair = 1:size(pairs,1)
        pair = pairs(iPair,:);
        fprintf('%-38s %6.2f', strjoin(names(pair), ' - '), R(pair(1), pair(2)));
        for k = 1:numel(wine.cultivarNames)
            Rk = corr(wine.X(wine.cultivar == k, pair));
            fprintf(' %11.2f', Rk(1,2));
        end
        fprintf('\n');
    end
end

%% FIGURES

figure('Name', 'Ch1 - dendrogram of the molecules');
dendrogram(tree, 0, 'Labels', names, 'Orientation', 'left', 'ColorThreshold', cutHeight);
xline(cutHeight, 'k:');
box off
xlabel('Distance (1 - |r|)')
title('Ch1: molecules that move together')

% Heatmap in dendrogram order, so each dial sits as one square.
figure('Name', 'Ch1 - correlation heatmap');
imagesc(R(order, order)); hold on
clim([-1 1]); colormap(gca, divergingMap(256)); axis square
cb = colorbar; cb.Label.String = 'Pearson r';
set(gca, 'XTick', 1:nMolecules, 'XTickLabel', names(order), 'XTickLabelRotation', 45, ...
    'YTick', 1:nMolecules, 'YTickLabel', names(order), 'TickLength', [0 0])
for iGroup = 1:numel(groups)
    pos = sort(find(ismember(order, groups{iGroup})));
    rectangle('Position', [pos(1)-0.5, pos(1)-0.5, numel(pos), numel(pos)], ...
        'EdgeColor', 'k', 'LineWidth', 2.5)
end
hold off
title('Ch1: correlation between molecules, dials outlined')

%% LOCAL FUNCTIONS

function map = divergingMap(n)
% Blue - white - red colormap for correlations from -1 to 1.
blue = [0.13 0.40 0.67];
red = [0.70 0.09 0.17];
half = floor(n/2);
t = linspace(0, 1, half)';
map = [blue + t .* (1 - blue); 1 - t .* (1 - red)];
end
