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

**The story** started as my own sequence of ideas, in bullet points. I used Claude to expand them into paragraphs and edit them.

**The first exploration** is mostly my own code, in MATLAB, my primary language for 15+ years. It is kept in `archive/v0-exploration/`.

**The current version** was built with AI assistance (Claude Code), which wrote the code for the analysis and the web page, proposed options and ran checks. I made the decisions, such as letting the groups of molecules define the sliders, and I questioned the results. Asking why the tree is cut at |r| = 0.5, for example, led to `ch1_threshold`.

A Python port, checked against the MATLAB results, is planned as part of my learning.

## Data and license

The data is the [Wine dataset](https://archive.ics.uci.edu/dataset/109/wine) from the UCI Machine Learning Repository, based on Forina et al. (1986) and shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Its original documentation is in `data/wine.names`.

The code is under the [MIT license](LICENSE).

---

Made by [Sergio Conde-Ocazionez](https://www.condeocazionez.com).
