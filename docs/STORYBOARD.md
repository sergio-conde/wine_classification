# Wine Story — Storyboard & Build Brief

Nov 19, 2026 · @Sergio Conde Ocazionez

## Premise & reader contract

The page opens with a promise and spends every chapter earning it: **"Tell me which wine you like, and I'll tell you which molecule to change."** Chapters 1 and 2 are the road; chapter 3 and the widget keep the promise.

**Stance.** The reader is a co-pilot, not an audience. The message is not "look how much analysis I can do" but "I know how to read this data, so let's explore it together." Every analysis has to earn its place by helping the reader use the widget. Anything that doesn't goes to *Keep exploring*.

**Audience.** Primary: industry hiring managers and data leads. They scan in about 30 seconds and reward rigor they can see without reading code. Secondary: curious non-technical readers who should still be able to play with the widget.

**Honest frame.** The dataset has no taste data, and a cultivar is a grape variety, not a dial you can turn. The counterfactual is a thought experiment: *what would this wine's chemistry need to look like to read as another cultivar?* Say this once, early and lightly, so no enologist can knock the story down.

**Language.** The page is in English.

## Story arc

Eight beats, built backwards from the widget: each one teaches the reader something they need in order to play. Each chapter closes on the question the next one answers.

| Beat | Reader takeaway | Figure | Minimal analysis |
| --- | --- | --- | --- |
| Hook | Pick a wine, get a molecule | Title + teaser of a wine crossing a border | None |
| Ch 1 · The dials | 13 molecules, but some move as one dial | Correlation heatmap with the three dials outlined | One correlation + hierarchical clustering on 1 − abs(r) |
| Ch 2 · The map | Chemistry alone draws three territories | LDA map with coloured decision regions | LDA + leave-one-out accuracy; k-means as one sentence |
| Ch 3a · The obvious dial | The model's top molecule isn't always the one *this* wine needs | Path on the map + P(class) curve along the dial | LDA posterior along the phenolic direction |
| Ch 3b · The recipe | The smallest change that crosses the border | Before/after bars per molecule | Counterfactual solver (L2, L1) |
| Ch 3c · Reality check | Cheap on paper ≠ possible in a bottle | Same recipe, constrained | Range bounds, correlated moves, Mahalanobis cost |
| Widget | Your turn | Interactive map + sliders | Exported model only |
| Epilogue | The same idea runs churn, pricing, QC | None | None |

## Chapter 1 — The dials

**The reader learns:** some molecules can't be turned one at a time. Cutting the clustering at |r| ≥ 0.5 leaves three groups that rise and fall together, the *dials*:

- **Phenolic block:** total phenols, flavonoids, OD280/OD315 and proanthocyanins (|r| 0.52–0.86).
- **Alcohol & proline** (r = 0.64).
- **Malic acid & hue** (r = −0.56): when one goes up, the other goes down.

This is why each widget slider moves a whole dial, not a single molecule.

**Keeps:**

- One Pearson correlation heatmap, ordered by the dendrogram, with the three dials outlined.
- Hierarchical clustering on 1 − abs(r) (average linkage, cut at |r| = 0.5) as the evidence behind the outlines, in one sentence or a small dendrogram. The phenolic block doesn't depend on the exact cut: any threshold between 0.46 and 0.59 gives the same four molecules.

**Copy note:** the dials move together *across* the 178 wines, largely because the cultivars differ in their whole chemical profile. Inside a single cultivar they are weaker, and alcohol & proline barely correlate at all (r = 0.04 within Grignolino). That's fine for the heist, which is precisely a move between cultivars, but the copy should not suggest the molecules are locked together inside every bottle.

**Moves to Keep exploring:** the Pearson vs Spearman comparison, Bonferroni correction, per-attribute distributions, the parallel-coordinates plot by cultivar.

**Closing question:** *if these dials define a wine, can chemistry alone tell the three cultivars apart?*

## Chapter 2 — The map

**The reader learns:** chemistry alone draws three territories, and how to read the map they will play on in chapter 3. This chapter is the widget's tutorial.

**Keeps:**

- LDA on all 13 standardized attributes, shown as an LD1–LD2 map with coloured decision regions. This is the same canvas the widget uses.
- One number: **98.88% leave-one-out accuracy** (2 of 178 wines misclassified), next to the 98.9% originally published for this dataset.
- k-means as one sentence of validation: on the 13 standardized molecules, without labels, it still finds k = 3 (highest mean silhouette) and agrees with the cultivars for 96.6% of the wines (adjusted Rand index 0.897). The territories are real, not imposed by the labels.
- How to read the axes: LD1 is mostly flavonoids, OD280/OD315 and total phenols (69% of the separation); LD2 is mostly alcohol, colour intensity and proline (31%).
- Mahalanobis distances between cultivar means: 1–2 = 5.34 (closest), 2–3 = 5.98, 1–3 = 7.75. This sets up chapter 3: turning a 2 into a 1 should be the cheapest crossing.

**Technical note worth one line on the page:** with three classes LDA has exactly two discriminants, so the LD1–LD2 map holds everything the classifier uses. It is the model, not a lossy projection of it.

**Moves to Keep exploring:** the k sweep (WCSS, silhouette), the contingency table, ARI vs number of PCs, LDA vs k-means head-to-head.

**Closing question:** *if the borders are this clear, what would it take to cross one?*

## Chapter 3 — The heist

The climax runs in three acts on one guided example, turning a typical Cultivar 2 wine into a Cultivar 1. That's the closest pair, so the cheapest heist. Expected outcomes below are hypotheses to verify in code before writing copy.

**3a · The obvious dial fails.** Start from the Cultivar 2 median wine. Turn the phenolic dial (all four molecules together, along their joint direction) across its observed range.

- Figure: the path on the LDA map, plus P(Cultivar 1) along the dial. In LD space the path is straight, but the posterior is not: it either shows a tipping point or stays flat.
- Hypothesis: it stays flat or barely moves, because phenolics mostly separate 1 from 3 on LD1, while 1 vs 2 lives in alcohol, proline and colour intensity on LD2.
- Story line: *the model's most important molecule isn't the one this wine needs.* If the data says otherwise, the beat becomes "here's the tipping point".

**3b · The minimal recipe.** Invert the question: what is the smallest change that makes LDA call this wine a Cultivar 1 with P ≥ 0.9?

- Everything is linear: "target score beats every other score by a margin" is a set of linear constraints. So L2 (smallest overall move, standardized units) is a QP, and L1 (fewest molecules) is an LP. Both are solved exactly.
- The L1 version is the promise kept, literally: *change this one molecule by this much.* For the median Grignolino it is proline alone, from 495 to 1305.
- Figure: before/after bars per molecule, in real units (% vol, mg/L).

**3c · Reality check.** Cheap on paper isn't the same as possible in a bottle.

- Constraints: only the widget's controls can move (each dial moves its molecules together, plus colour intensity; every other molecule stays put); values stay inside the observed range; cost measured with Mahalanobis on the within-class covariance. The realistic recipe is therefore a slider setting the reader can reproduce.
- Figure: the naive, sparse and realistic recipes side by side. Chapter 1's dials pay off here.
- Plausibility test, reused by the widget: Mahalanobis distance to the nearest cultivar beyond the chi-square 99th percentile (13 df) means "no wine in the dataset looks like this".

**Then the hand-off:** "Now you try." The widget opens with the same wine and the same map.

**Bonus level (optional):** 3 → 1, the farthest pair, as the hard mode in the widget.

## Widget spec

One map, a handful of dials, and an honest readout. It runs entirely in the browser from exported JSON, with no backend.

**Canvas**

- LD1–LD2 map with coloured decision regions, the 178 real wines as faint dots, and the reader's wine as a bold dot leaving a trail.
- On mobile the sliders stack under the map.

**Controls**

- Start from: *a typical Cultivar 1 / 2 / 3 wine* (class median). Target: any other cultivar.
- Sliders: **Phenolic block**, **Alcohol & proline** and **Malic acid & hue** (the three dials from chapter 1, each moving its molecules together) and **Colour intensity**. The other molecules stay at the starting wine's values.
- Slider rule: every dial found in chapter 1 is one slider. A molecule outside the dials gets its own slider only if it closely follows an axis of the map (|structure correlation| ≥ 0.7 with LD1 or LD2); today that is only colour intensity.
- Buttons: *Show me the realistic recipe* (animates the sliders to the precomputed realistic recipe) and *Reset*.

**Readouts**

- P(class) bars for the three cultivars.
- "You crossed the border" when the target's P passes the chosen threshold.
- Plausibility badge: *a real wine* / *stretching it* / *no wine in the dataset looks like this* (Mahalanobis test from 3c).

**Behaviour**

- Guided mode first: the 3a/3b demo plays as the reader scrolls. Free mode unlocks after.
- Slider ranges clamp to the dataset min–max plus a small margin, so readers can stretch but not break the chemistry.
- Maths per frame: standardize, class scores = W·x + b, softmax for posteriors, projection to LD1–LD2. All of it comes from `model.json`.

## Epilogue & Keep exploring

**Epilogue (one short paragraph).** What chapter 3 did has a name in industry: a *counterfactual explanation*. It's the same question as "what would need to change for this customer not to churn?", "for this loan to be approved?" or "for this batch to pass QC?". The wine is the toy; the method is the job.

**Keep exploring (collapsed by default, allowed to get technical):**

- Pearson vs Spearman correlation, with Bonferroni correction
- Hierarchical clustering details (linkage, distance choice)
- Full k-means: k sweep with WCSS and silhouette, contingency table
- ARI vs number of PCA components, and why more PCs dilute k-means
- LDA vs k-means head-to-head
- Later: other classifiers, if they add a point rather than a badge

## Code architecture

MATLAB is the canonical analysis, Python is a verified port, and the portfolio page (story figures and widget) only consumes JSON. The whole story stands on Sergio's strongest language.

&#91;embedded content: repo architecture · MATLAB canonical, Python port, JS widget\]

The JSON files are the contract between the three parts. If MATLAB and Python both produce them identically, the port is proven.

**Principles**

- One script per chapter. Every figure in the story comes from exactly one function. No figure in the story means no code in v1.
- Toolboxes: Statistics and Machine Learning (`fitcdiscr`, `linkage`) and Optimization (`linprog`, `quadprog`). The Python port also lets readers without a MATLAB licence run it.
- README wording: *"The analysis is in MATLAB, my primary language for 15+ years. A Python port, checked against the MATLAB results, is planned as part of my learning."* Update it once the port exists. The README also says what was built with AI assistance.
- Portfolio tags: `MATLAB` · `Python (port)` · `JavaScript`.

**JSON contract**

| File | Holds | Used by |
| --- | --- | --- |
| `model.json` | Feature names + units, scaler mean/SD, observed and slider ranges, controls (dials and single-molecule sliders: molecules, direction, ranges), per cultivar: name, prior, class mean, W and b, map centroid, starting wine and its slider positions; pooled covariance and its inverse, LD projection (13 × 2), plausibility cutoff | Widget, chapter 2–3 figures, parity test |
| `wines.json` | 178 wines: raw values, cultivar, LD1, LD2 | Widget map, chapter 2 map, parity test |
| `recipes.json` | Per origin → target pair and threshold (0.5, 0.9): naive, sparse and realistic recipes, with the molecule changes, end slider positions, probabilities and plausibility | Chapter 3 figures, widget's recipe button |
| `figures.json` | Chapter 1: Pearson correlation matrix, molecule tree and dendrogram order. Chapter 2: leave-one-out accuracy and the misclassified wines, k-means results, structure correlations of LD1/LD2 | Chapter 1–2 figures, parity test |

All story figures are drawn in the browser from these files, so they share the portfolio's fonts and palette. Chapter 3a's dial path and probability curve need no extra file: the page computes them with the same model maths as the widget.

**Repo layout**

```
matlab/   ch1_dials.m · ch2_map.m · ch3_counterfactual.m · export_json.m
          + shared: loadWine · fitWineModel · findDials · validateModel · solveRecipe · drawLDMap
python/   port (after v1) · test_parity.py
data/     wine.data · model.json · wines.json · recipes.json · figures.json
keep_exploring/   optional extra analyses, a possible complement to the story
archive/  the exploratory phase (also tagged v0-exploration)
```

The widget is not built here: it is a React component that lives only in the portfolio.

**Portfolio integration (scondeinsights, Next.js App Router)**

- The story lives at `/projects/wine-heist`. One folder per project under the route group `app/projects/(stories)/`, which gives every project page the same layout without touching the `/projects` index: `app/projects/(stories)/wine-heist/` holds `page.mdx` (the story), its own components (figures and `WineHeist.tsx`, marked `'use client'`) and its data.
- Prose in MDX through the official `@next/mdx` package: the story reads as text, and components drop in where they belong (`<WineHeist />`).
- Data in `app/projects/(stories)/wine-heist/data/*.json`, imported by the components rather than fetched, copied from the analysis repo's `data/` with `npm run sync:wine`. The analysis repo stays the source of truth.
- The Projects grid reads one registry file, `content/projects.ts` (slug, title, one-line hook, tags, status). A new project = one folder + one registry entry.
- Components shared by several projects go to `app/components/`; anything specific to one story stays in its folder.
- Remove the empty root `posts/` and `projects/` folders. Blog posts later follow the same pattern under `app/blog/<slug>/page.mdx`.
- Static by default: no API routes, no database.

## Open decisions & build order

Chapter 3 gets built first in code: the climax decides what chapters 1 and 2 have to teach.

**Open decisions**

- [x] Cultivar names: 1 = Barolo (Nebbiolo grape), 2 = Grignolino, 3 = Barbera. Inferred from the class counts (59 / 71 / 48) and row order of Forina et al. (1986), of which the UCI data is a 13-variable subset, and consistent with the chemistry. A final check against a citable source is still pending (Sergio).
- [x] Guided pair: 2 → 1. The 3a check confirmed the hypothesis: along the whole observed range of the phenolic dial, P(1) never rises above 0.000 for the median cultivar-2 wine.
- [x] Correlation shown in chapter 1: Pearson. Spearman gives the same picture (it differs by at most 0.08 within the phenolic block). The copy should say the block moves together *across* the 178 wines: within each cultivar it is much weaker.
- [x] Dial threshold: |r| = 0.5, a convention (moderate correlation) that falls inside one of the three widest gaps of the dendrogram. The widest gap would leave a single pair, total phenols and flavanoids, close to a redundancy. The dials are reasonable rather than unquestionable: resampling the wines brings back each one in 68–93% of the cases, and the three together, with no extra group, in 38% (`matlab/ch1_threshold.m`).
- [x] Starting wine: the class median, so the result speaks for the typical wine rather than for whichever wines the dataset happens to hold. The real wine closest to the median is kept as a robustness check. The same rule applies to all three cultivars in the widget.
- [ ] "Crossed the border" threshold: P ≥ 0.5 or P ≥ 0.9.
- [x] Final slider set: the sliders follow the associations found in chapter 1, not the molecules an L1 recipe happens to use. Every dial is one slider (phenolic block, alcohol & proline, malic acid & hue); a molecule outside the dials gets its own slider only if it closely follows an axis of the map (|structure correlation| ≥ 0.7), which today is colour intensity. This keeps the game flexible without straying far from how real wines are built, and the realistic recipe uses only these controls.

**Build order**

1. Freeze this storyboard.
2. MATLAB, chapter 3 first: verify the 3a hypothesis and compute the three recipes for 2 → 1.
3. MATLAB, chapters 1–2 as a clean pipeline + JSON export.
4. Widget prototype: ugly but working, to check that playing with it feels good.
5. Page copy, written against the real numbers.
6. Design polish inside the portfolio; update the old mockup (stack order, tags).
7. Python port + parity tests.
8. Keep exploring appendix.

**Out of scope for v1:** other classifiers, hyperparameter searches, any analysis without a figure in the story.
