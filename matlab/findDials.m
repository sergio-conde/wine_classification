function [groups, tree, cutHeight, R, order] = findDials(X, rMin)
% FINDDIALS  Groups of molecules that rise and fall together: the dials.
%
% Hierarchical clustering of the molecules with distance 1 - |r| (Pearson,
% sign ignored) and average linkage, cut at |r| = rMin. Every group with
% more than one molecule is a dial.
%
%   groups     cell array of column indices, largest group first
%   tree       linkage tree (for the dendrogram)
%   cutHeight  distance at which the tree is cut (1 - rMin)
%   R          Pearson correlation matrix
%   order      molecules in dendrogram order (each merge lists its first
%              branch, then its second), so every group is contiguous

nMolecules = size(X, 2);
R = corr(X);
D = 1 - abs(R);
D(1:nMolecules+1:end) = 0;
tree = linkage(squareform(D), 'average');
cutHeight = 1 - rMin;

labels = cluster(tree, 'Cutoff', cutHeight, 'Criterion', 'distance');
groups = {};
for g = unique(labels)'
    members = find(labels == g)';
    if numel(members) > 1
        groups{end+1} = members; %#ok<AGROW>
    end
end
[~, groupOrder] = sortrows([-cellfun(@numel, groups)', cellfun(@min, groups)']);
groups = groups(groupOrder);

order = leaves(2 * nMolecules - 1);

    function ids = leaves(node)
        % Nodes 1..n are molecules; node n+i is the cluster made by merge i.
        if node <= nMolecules
            ids = node;
        else
            ids = [leaves(tree(node - nMolecules, 1)), leaves(tree(node - nMolecules, 2))];
        end
    end
end
