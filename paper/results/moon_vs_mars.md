# Moon or Mars? Does the engine tell them apart?

Script: `paper/moon_vs_mars.py` (seed 20261214). Run 14 December 2026 against the finished engine, with nothing in the engine changed. Main ranking system (`all_variables`), every target in its primary construction: Moon 12 variables, Mars 11 (terrain and thermal, no composition). Machine-readable: `moon_vs_mars.json`.

Asked after literature entry 9: the Qaidam box has 69% of its cells in Earth's best 1% for the Moon but 15% for Mars. The questions and measures were fixed in the script before it was run.

## Short answer

**Partly.** About **half** of Earth's best places are shared by the two bodies: the cold, high, dry ground that suits both. The other half separates in the direction the literature expects:
- Moon-leaning places are **cold deserts** (Qaidam, the lower Atacama, Hawaii's lava).
- Mars-leaning places are **even colder tundra and high-mountain ground**, plus the Antarctic Dry Valleys.

## Q1. Overlap of best-1% sets, target by target

Jaccard overlap: 0 means no shared cells, 1 means identical sets. Two random 1% sets would give 0.005.

| pairs | n | median overlap | range | rank correlation over all of Earth (median) |
|---|---|---|---|---|
| Moon target vs Mars target | 54 | **0.30** | 0.17–0.51 | 0.58 |
| Moon vs Moon | 36 | 0.52 | 0.31–0.86 | 0.97 |
| Mars vs Mars | 15 | **0.90** | 0.77–0.95 | 0.99 |

- Moon–Mars overlap is far above chance (60×), but well below the overlap within either body. So the engine does separate the bodies, but not cleanly.
- **The six Mars zones are almost the same target to the engine** (0.90 overlap). It hardly tells Jezero from Deuteronilus Mensae.
- The Moon targets differ more among themselves. The flat Slater Plain overlaps Mars most (0.46–0.51); the steep peaks and rims (Cabeus B, Malapert, Nobile Rim 1) overlap least (0.17–0.22).

## Q2. One score per body

A cell's Moon score is its median percentile over the 9 Moon targets; its Mars score is the median over the 6 Mars zones.
- **51.7%** of the best 1% by Mars score is also in the best 1% by Moon score. Chance would be 1%.
- Rank correlation of the two scores over all scored Earth cells: 0.58.

## Q3. What kind of ground leans which way

Cells in the best 1% of one body, split by where they sit for the other body. Climate classes are Köppen: ET = tundra / high mountain, EF = ice cap, BWk = cold desert, BSk = cold steppe.

| group | cells | main climate classes | median latitude | known regions inside |
|---|---|---|---|---|
| **both** (best 1% for both) | 16,771 | ET 57%, BWk 25%, BSk 13% | 32° | Atacama 4,740, Qaidam 437 |
| mostly Moon (Mars percentile 1–10) | 14,327 | **BWk 59%**, ET 19%, BSk 12% | 36° | Qaidam 3,110, Atacama 2,789, Hawaii 38 |
| only Moon (Mars percentile ≥ 10) | 1,358 | BWk 64%, BSk 10% | 41° | Atacama 22, Hawaii 21 |
| mostly Mars (Moon percentile 1–10) | 15,556 | **ET 89%** | 32° | Atacama 945, Qaidam 301, Dry Valleys 6 |
| only Mars (Moon percentile ≥ 10) | 129 | ET 75%, EF 25% | 15° | Dry Valleys 4 |

## Q4. The five known-region boxes

| region | cells | in Moon best 1% | in Mars best 1% | leans |
|---|---|---|---|---|
| Atacama and Altiplano | 11,037 | 68.4% | 51.5% | both |
| Qaidam basin | 4,958 | **71.5%** | 14.9% | Moon |
| Hawaii (Mauna Loa) | 257 | 23.0% | **0.0%** | Moon only |
| Antarctic Dry Valleys | 99 | 1.0% | **11.1%** | Mars only |
| Iceland | 2,525 | 0.0% | 0.0% | neither |

- **Hawaii leans to the Moon** and **the Dry Valleys lean to Mars**. That is what the field literature says: Hawaii's lava fields are lunar training ground (PISCES), and the Dry Valleys are the classic cold Mars analogue (Marchant & Head 2007).
- **Qaidam leans to the Moon.** It is proposed in the literature as a Mars analogue (Xiao et al. 2017), but for its landforms and salts, which the engine does not measure.

## Caveats

- Moon and Mars use slightly different variable sets: the Moon's has composition, the Mars primary construction does not. Some of the difference may come from that. Composition changes the Moon's best 1% very little, though (0.96 overlap without it, `SUMMARY.md` §2).
- Temperature drives both rankings (`SUMMARY.md` §2), so the shared half is mostly "cold and high".
