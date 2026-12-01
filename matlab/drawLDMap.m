function drawLDMap(model, wine)
% DRAWLDMAP  The LD1-LD2 map: coloured decision regions (found by
% classifying a fine grid of points on the plane) with the 178 wines on
% top. Leaves hold on so callers can add paths and markers.

wineLD = model.toLD(model.Z);
g1 = linspace(min(wineLD(:,1)) - 1.5, max(wineLD(:,1)) + 1.5, 400);
g2 = linspace(min(wineLD(:,2)) - 1.5, max(wineLD(:,2)) + 1.5, 400);
[G1, G2] = meshgrid(g1, g2);
[~, region] = max(model.posteriorLD([G1(:) G2(:)]), [], 2);

colors = lines(3);
imagesc(g1, g2, reshape(region, size(G1)), 'AlphaData', 0.25); hold on
set(gca, 'YDir', 'normal')
colormap(gca, colors)
groups = categorical(wine.cultivar, 1:3, wine.cultivarNames);
gscatter(wineLD(:,1), wineLD(:,2), groups, colors, '.', 10)
box off; xlabel('LD1'); ylabel('LD2')
end
