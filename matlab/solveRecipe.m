function [delta, margin, ok] = solveRecipe(kind, z0, model, target, pTarget, phenolicIdx)
% SOLVERECIPE  Smallest change delta (standardized units) to the wine z0
% that makes the model call it the target cultivar with probability
% pTarget.
%
%   kind 'L2'   smallest overall move, all molecules free (QP)
%        'L1'   fewest molecules changed (LP)
%        'real' values stay within the observed ranges, the phenolic block
%               moves as one unit, and the cost is the Mahalanobis
%               distance, so moves against the natural correlations
%               between molecules cost more (QP)
%
% Requiring the target's score to beat every other score by a margin is a
% set of linear constraints, so each recipe is an exact QP or LP. With
% three cultivars, P(target) >= pTarget is not itself linear, so the margin
% is found by bisection between log(p/(1-p)) and log(2p/(1-p)), which
% bracket P(target) = pTarget.

lo = log(pTarget / (1 - pTarget));
hi = log(2 * pTarget / (1 - pTarget));
[delta, ok] = solveForMargin(kind, hi, z0, model, target, phenolicIdx);
margin = hi;
if ~ok, return, end
for iter = 1:60
    mid = (lo + hi) / 2;
    [dMid, okMid] = solveForMargin(kind, mid, z0, model, target, phenolicIdx);
    pMid = model.posterior(z0 + dMid);
    if okMid && pMid(target) >= pTarget
        hi = mid; delta = dMid; margin = mid;
    else
        lo = mid;
    end
end
end

function [delta, ok] = solveForMargin(kind, margin, z0, model, target, phenolicIdx)
% One recipe for a fixed margin.
nMol = numel(z0);
others = setdiff(1:size(model.W,1), target);
dW = model.W(target,:) - model.W(others,:);
A = -dW;
c = dW * z0' + model.b(target) - model.b(others) - margin;
opts = optimoptions('quadprog', 'Display', 'off');
switch kind
    case 'L2'
        [delta, ~, flag] = quadprog(2 * eye(nMol), zeros(nMol,1), A, c, [], [], [], [], [], opts);
    case 'L1'
        % delta is split into positive and negative parts, both >= 0.
        lpOpts = optimoptions('linprog', 'Display', 'off');
        [u, ~, flag] = linprog(ones(2*nMol,1), [A -A], c, [], [], zeros(2*nMol,1), [], lpOpts);
        if flag > 0, delta = u(1:nMol) - u(nMol+1:end); end
    case 'real'
        % delta = E * u: each non-phenolic molecule moves freely, while the
        % four phenolic molecules share a single step along the phenolic
        % direction.
        freeIdx = setdiff(1:nMol, phenolicIdx);
        E = zeros(nMol, numel(freeIdx) + 1);
        E(freeIdx, 1:numel(freeIdx)) = eye(numel(freeIdx));
        E(phenolicIdx, end) = model.phenolicDir;
        H = 2 * (E' / model.Sigma * E);
        H = (H + H') / 2;
        Abox = [E; -E];
        cBox = [model.zMax' - z0'; z0' - model.zMin'];
        [u, ~, flag] = quadprog(H, zeros(size(E,2),1), [A * E; Abox], [c; cBox], [], [], [], [], [], opts);
        if flag > 0, delta = E * u; end
end
ok = flag > 0;
if ok
    delta = delta(:)';
else
    delta = zeros(1, nMol);
end
end
