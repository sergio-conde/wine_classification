# The Wine Heist

*Tell me which wine you like, and I'll tell you which molecule to change.*

[![The Wine Heist: what would it take to turn a Grignolino into a Barolo?](docs/wine-heist.png)](https://www.condeocazionez.com/projects/wine-heist)

If you prefer another variety of wine, how close could yours get to it, and what would it take? This repository holds the analysis behind that story: 178 Italian wines, three varieties, 13 chemical measurements each.

**[Read the story and turn the dials yourself →](https://www.condeocazionez.com/projects/wine-heist)**

## What it finds

1. **The molecules don't move alone.** Three groups rise and fall together, like dials wired to each other: a phenolic block, alcohol & proline, and malic acid & hue.
2. **Chemistry alone tells the varieties apart.** A linear discriminant model places 176 of 178 wines in the right variety when it has never seen them (leave-one-out, 98.9%).
3. **The obvious dial fails.** Turning the phenolic block, the most important group in the model, never makes a typical Grignolino read as a Barolo.
4. **A realistic recipe exists.** On paper, a 164% jump in proline is enough. Moving along the dials, the way these wines differ, lands closer to a typical Barolo.

The method has a name in industry: a *counterfactual explanation*. It answers "what would need to change for this customer not to leave?" just as well.

## Run it

You need MATLAB with the Statistics and Machine Learning Toolbox and the Optimization Toolbox. It was last run on R2024a. From the `matlab/` folder, run any of these scripts on its own:

| Script | What it answers |
| --- | --- |
| `ch1_dials` | Which molecules move together? |
| `ch1_threshold` | Why is the tree of molecules cut at \|r\| = 0.5, and how solid are the dials? |
| `ch2_map` | Can chemistry alone tell the varieties apart, and what separates them? |
| `ch3_counterfactual` | Does the phenolic dial work? What is the smallest change that does? (chapters 3 and 4 of the story) |
| `export_json` | Writes the four JSON files that the web page reads |

The other files are shared functions. `loadWine` holds the data and the settings of the story, and `fitWineModel` builds the model that every chapter uses.

## What's in the repository

- `matlab/`: the analysis, one script per chapter.
- `data/`: the original dataset, and the JSON files exported for the page (`model`, `wines`, `recipes`, `figures`). Nothing is trained in the browser: the page only applies the exported model.
- `docs/STORYBOARD.md`: the plan of the story and the decisions behind it.
- `archive/v0-exploration/`: the first exploration, before it became a story.

## Good to know

- **There is no taste in the data.** This is a thought experiment about what the chemistry would need to look like, not advice for a winemaker.
- **The dials describe how the varieties differ**, not laws of wine chemistry. Within a single variety, most of these links are weaker.
- **The names of the varieties are inferred.** The dataset only labels them 1, 2 and 3. Barolo, Grignolino and Barbera match the counts and the chemistry reported in the original study.
- **Several measurements have no documented units**, so most changes are given in standard deviations.

## How it was made

**The question and the frame.** Mine: a counterfactual "heist" between wine
varieties, told as a story that non-experts can follow.

**The analysis.** The first exploration (`archive/v0-exploration`) is mostly my
own MATLAB code, backed by 15+ years of MATLAB practice. The current version
was built with Claude Code, which wrote the analysis and web code, proposed
options and ran checks. I directed it and made the methodological decisions:
using the groups of molecules as the sliders, where to cut the dendrogram and
why, which loose molecule gets its own slider, starting from the typical
(median) wine rather than a convenient real one, and treating the χ² cutoff as
a yardstick rather than a wall. I also questioned the results; one of those questions
became a script of its own, the check on where to cut the tree.

**The story.** A first version was already online when I decided it should be
told differently. I wrote the core of the current one myself, as a single
paragraph in Spanish: the alchemist's wish, wines as small pieces of information, rigor as
what turns a wish into the best alternative within reach, and the limits of
what's possible. I then used Claude to turn it into chapters in English and
edit them, adding details and corrections as short notes along the way.
I reviewed every sentence, number and figure before publishing.

**Review went both ways.** The AI caught inconsistencies in my drafts, such as
a method detail that didn't match the code, and I caught and corrected its
errors, such as a sentence that overstated a result. Decisions and their
reasoning are recorded in [`docs/STORYBOARD.md`](docs/STORYBOARD.md).

**Next.** A Python port, checked against the MATLAB results, as part of my
own learning.

What's true, and what's worth saying, is my call. The AI helps me say it
faster and check it harder.

## Data and license

The data is the [Wine dataset](https://archive.ics.uci.edu/dataset/109/wine) from the UCI Machine Learning Repository, based on Forina et al. (1986) and shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Its original documentation is in `data/wine.names`.

The code is under the [MIT license](LICENSE).

---

Made by [Sergio Conde-Ocazionez](https://www.condeocazionez.com).
