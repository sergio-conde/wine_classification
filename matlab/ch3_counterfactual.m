%% CHAPTER 3 - THE HEIST
% What would a typical Grignolino's chemistry need to look like for a
% linear discriminant model (LDA) to read it as a Barolo?
%   3a  The obvious dial: move the phenolic block along its joint
%       direction and follow the wine on the LDA map.
%   3b  The minimal recipe: the smallest change that makes the model call
%       the wine a Barolo with probability >= pTarget, measured two ways:
%       L2 (smallest overall move) and L1 (fewest molecules changed).
%   3c  Reality check: the same question using only the widget's controls
%       (each dial moves its group of molecules together), with values
%       kept inside the observed ranges and the cost measured with the
%       Mahalanobis distance. The answer is a slider setting the reader
%       can reproduce.
%
% Requires the Statistics and Machine Learning Toolbox and the
% Optimization Toolbox.

clear; clc

wine = loadWine();
model = fitWineModel(wine);
names = wine.names;
nMolecules = numel(names);
controls = model.controls;
phenolic = controls(strcmp({controls.key}, 'phenolic'));
phenolicIdx = phenolic.idx;

% The heist: make a Grignolino (cultivar 2) read as a Barolo (cultivar 1)
% with at least 90% probability.
origin = 2;
target = 1;
pTarget = 0.9;

% The phenolic dial: a wine's position is its score on the joint direction
% of the phenolic block.
dialDir = zeros(1, nMolecules);
dialDir(phenolicIdx) = phenolic.direction;
dialScores = model.Z(:,phenolicIdx) * phenolic.direction';

fprintf('Widget controls (molecule: weight on the control''s direction):\n');
for iCtrl = 1:numel(controls)
    c = controls(iCtrl);
    loadings = arrayfun(@(i) sprintf('%s %+.2f', names{c.idx(i)}, c.direction(i)), 1:numel(c.idx), ...
        'UniformOutput', false);
    fprintf('   %-24s %-9s %s\n', c.name, c.type, strjoin(loadings, ', '));
end

%% STARTING WINES
% The heist starts from the median Grignolino (median of each molecule),
% so the result speaks for the typical wine rather than for whichever
% wines the dataset happens to hold. As a robustness check it is repeated
% from the real Grignolino closest to that median (Mahalanobis distance).

zMedian = model.standardize(median(wine.X(wine.cultivar == origin,:)));
originRows = find(wine.cultivar == origin);
[~, nearest] = min(model.mahal2(model.Z(originRows,:), zMedian));
realRow = originRows(nearest);

starts = struct('label', {'Median Grignolino', sprintf('Real Grignolino (row %d)', realRow)}, ...
    'z', {zMedian, model.Z(realRow,:)});

% Plausibility test: if a wine's squared Mahalanobis distance to every
% cultivar mean exceeds the 99th percentile of a chi-square with 13 degrees
% of freedom, no wine in the dataset looks like it.
chi2Cut = chi2inv(0.99, nMolecules);

for iStart = 1:numel(starts)
    z0 = starts(iStart).z;
    fprintf('\n================ START: %s ================\n', starts(iStart).label);
    fprintf('Posterior at start: P1=%.3f  P2=%.3f  P3=%.3f\n', model.posterior(z0));
    printPlausibility(model, z0, chi2Cut);

    %% 3a - turn the phenolic dial across its observed range
    % Only the four phenolic molecules move; the other nine stay at the
    % starting wine's values.
    dialStart = z0(phenolicIdx) * phenolic.direction';
    dial = linspace(min(dialScores), max(dialScores), 201)';
    pathZ = z0 + (dial - dialStart) * dialDir;
    pathPost = model.posterior(pathZ);
    pathLD = model.toLD(pathZ);

    fprintf('\n3a - phenolic dial from %.2f to %.2f (start at %.2f)\n', dial(1), dial(end), dialStart);
    for iEnd = [1 numel(dial)]
        rawEnd = model.toRaw(pathZ(iEnd,:));
        fprintf('   dial %+.2f: P1=%.3f P2=%.3f P3=%.3f  LD=(%.2f, %.2f)  phenolics=[%s]\n', ...
            dial(iEnd), pathPost(iEnd,:), pathLD(iEnd,:), sprintf('%.2f ', rawEnd(phenolicIdx)));
    end
    [maxP1, iMax] = max(pathPost(:,target));
    fprintf('   max P(cultivar %d) along the dial: %.3f at dial %+.2f\n', target, maxP1, dial(iMax));
    for k = 1:numel(wine.cultivarNames)
        reportCrossing(dial, pathPost(:,k), k, [0.5 pTarget]);
    end

    %% 3b / 3c - recipes
    % Three answers to "what is the smallest change that makes the model
    % call this wine the target cultivar with P >= pTarget?" (see
    % solveRecipe for the exact formulations).
    recipes = struct('name', {'L2 (naive)', 'L1 (sparse)', 'Realistic'}, 'kind', {'L2', 'L1', 'real'});
    for iRec = 1:numel(recipes)
        [delta, margin, ok] = solveRecipe(recipes(iRec).kind, z0, model, target, pTarget);
        recipes(iRec).delta = delta;
        recipes(iRec).ok = ok;
        if ~ok
            fprintf('\n%s: infeasible\n', recipes(iRec).name);
            continue
        end
        zEnd = z0 + delta;
        recipes(iRec).zEnd = zEnd;
        fprintf('\n%s  (margin %.3f)  P1=%.3f P2=%.3f P3=%.3f\n', recipes(iRec).name, margin, model.posterior(zEnd));
        fprintf('   L2 size %.2f SD | Mahalanobis cost %.2f | molecules changed: %d\n', ...
            norm(delta), sqrt(delta / model.Sigma * delta'), sum(abs(delta) > 1e-6));
        printPlausibility(model, zEnd, chi2Cut);
        fprintf('   %-22s %9s %9s %9s %7s\n', 'Molecule', 'start', 'change', 'end', 'range?');
        x0 = model.toRaw(z0);
        x1 = model.toRaw(zEnd);
        for iMol = find(abs(delta) > 1e-6)
            rangeFlag = 'ok';
            if zEnd(iMol) < model.zMin(iMol) - 1e-9 || zEnd(iMol) > model.zMax(iMol) + 1e-9
                rangeFlag = 'OUT';
            end
            fprintf('   %-22s %9.3f %+9.3f %9.3f %7s\n', names{iMol}, x0(iMol), x1(iMol) - x0(iMol), x1(iMol), rangeFlag);
        end
        if strcmp(recipes(iRec).kind, 'real')
            fprintf('   Slider settings (dials in SD units, molecules in raw units):\n');
            c0 = model.controlValues(z0);
            c1 = model.controlValues(zEnd);
            for iCtrl = 1:numel(controls)
                fprintf('   %-22s %9.3f -> %9.3f\n', controls(iCtrl).name, c0(iCtrl), c1(iCtrl));
            end
        end
    end
    starts(iStart).pathLD = pathLD;
    starts(iStart).pathPost = pathPost;
    starts(iStart).dial = dial;
    starts(iStart).dialStart = dialStart;
    starts(iStart).recipes = recipes;
end

%% FIGURES
% All figures use the median Grignolino.

s = starts(1);
z0LD = model.toLD(s.z);

figure('Name', '3a - phenolic dial on the LDA map');
drawLDMap(model, wine);
plot(s.pathLD(:,1), s.pathLD(:,2), 'k-', 'LineWidth', 2, 'DisplayName', 'Phenolic dial')
plot(z0LD(1), z0LD(2), 'kp', 'MarkerSize', 16, 'MarkerFaceColor', 'w', 'DisplayName', s.label)
plot(s.pathLD(1,1), s.pathLD(1,2), 'kv', 'MarkerFaceColor', 'k', 'DisplayName', 'Dial at minimum')
plot(s.pathLD(end,1), s.pathLD(end,2), 'k^', 'MarkerFaceColor', 'k', 'DisplayName', 'Dial at maximum')
title('3a: turning the phenolic dial')

figure('Name', '3a - posterior along the dial');
plot(s.dial, s.pathPost, 'LineWidth', 2); hold on
xline(s.dialStart, 'k--', 'start'); yline(pTarget, ':'); yline(0.5, ':')
hold off; box off; ylim([0 1])
xlabel('Phenolic dial (block score, SD units)'); ylabel('Probability')
legend(wine.cultivarNames, 'Location', 'best')
title('3a: probability of each cultivar along the phenolic dial')

figure('Name', '3b/3c - recipes on the LDA map');
drawLDMap(model, wine);
plot(z0LD(1), z0LD(2), 'kp', 'MarkerSize', 16, 'MarkerFaceColor', 'w', 'DisplayName', s.label)
markers = {'ko', 'ks', 'kd'};
for iRec = find([s.recipes.ok])
    endLD = model.toLD(s.recipes(iRec).zEnd);
    plot([z0LD(1) endLD(1)], [z0LD(2) endLD(2)], 'k-', 'HandleVisibility', 'off')
    plot(endLD(1), endLD(2), markers{iRec}, 'MarkerSize', 10, 'MarkerFaceColor', 'w', ...
        'DisplayName', s.recipes(iRec).name)
end
title('3b/3c: three recipes to cross the border')

figure('Name', '3b/3c - recipe changes per molecule');
okRec = find([s.recipes.ok]);
bar(reshape([s.recipes(okRec).delta], nMolecules, []))
set(gca, 'XTick', 1:nMolecules, 'XTickLabel', names, 'XTickLabelRotation', 45, 'Box', 'off')
ylabel('Change (SD units)'); legend({s.recipes(okRec).name}, 'Location', 'best')
title('3b/3c: change per molecule, median Grignolino \rightarrow Barolo')

%% LOCAL FUNCTIONS

function printPlausibility(model, z, chi2Cut)
% Compares the distance to the nearest cultivar mean with the chi-square
% cutoff.
[d2Min, kMin] = model.nearestMahal2(z);
verdict = "inside";
if d2Min > chi2Cut, verdict = "NO wine in the dataset looks like this"; end
fprintf('   Plausibility: d2 to nearest mean (cultivar %d) = %.1f vs chi2 99%% = %.1f -> %s\n', ...
    kMin, d2Min, chi2Cut, verdict);
end

function reportCrossing(dial, p, k, levels)
% Prints where along the dial the probability of cultivar k crosses each
% of the given levels.
for level = levels
    above = p >= level;
    if ~any(above)
        fprintf('   P(%d) never reaches %.1f\n', k, level);
    elseif all(above)
        fprintf('   P(%d) >= %.1f along the whole dial\n', k, level);
    else
        flips = find(diff(above) ~= 0);
        fprintf('   P(%d) crosses %.1f at dial %s\n', k, level, sprintf('%+.2f ', dial(flips)));
    end
end
end
