# Paper analyses: summary

Full tables: `analyses_moon.md`, `analyses_mars.md` (machine-readable: `analyses_*.json`). Script: `paper/analyses.py` (seed 20261209). Run on 9 December 2026 against the finished engine, with nothing in the engine changed. Main ranking system (`all_variables`); Mars zones use their primary construction (terrain + thermal, no composition).

Rank percentile: 0 = best cell on Earth, 50 = chance.

## 1. Independent validation: do published analog sites rank well?

The engine was never given these sites. Site lists were fixed before results were seen.

| body | site set | n | mean percentile | p vs random land | p vs latitude-matched land | sites in best 10% |
|---|---|---|---|---|---|---|
| Moon | lunar analog sites (Apollo training etc.) | 9 | **25.9** | 0.005 | 0.051 | 44% |
| Mars | all Mars-tagged USGS/catalogue sites | 34 | **31.2** | 0.0001 | 0.0015 | 41% |
| Mars | climate/terrain subset (desert, polar, permafrost...) | 10 | **17.0** | 0.0003 | 0.004 | 60% |
| both | impact craters, no body given (contrast set) | 177 | 46–49 | n.s. | n.s. | ~5% |

- **Moon:** Cinder Lake Crater Field (3.1), Meteor Crater (3.3), Black Point Lava Flow (3.5) and Mauna Kea / PISCES (3.8) all fall in Earth's best 4%. Sites chosen for impact history (Ries, Sudbury, Haughton) do not, as expected: the engine cannot see shock geology.
- **Mars:** Atacama (1.2), Beacon Valley (1.3), Qaidam (1.7), Dry Valleys (2.0), Namib (3.7) top the list. Sites chosen for mineralogy or biology (Rio Tinto, Pilbara, Jaroso, Tenerife) do not.
- **Latitude-matched null.** It asks whether the sites still win against random places at the *same* latitude. For Mars, yes (p = 0.0015). For the Moon it is borderline on the full model (p = 0.051) but strong on terrain alone (p = 0.004, see 2).
- **Craters** do not rank on the full model. A 6–7 km cell cannot resolve most of them. This shows the result is not something any list of famous places would get.

## 2. Ablation: which variables drive the ranking?

Jaccard overlap of each variant's best 1% with the full model's best 1%, median over targets:

| variant | Moon (9) | Mars (6) |
|---|---|---|
| without composition | 0.96 | (not in model) |
| without terrain (= thermal ± composition) | 0.45 | 0.79 |
| without thermal (= terrain ± composition) | 0.10 | 0.01 |
| composition only | 0.01 | — |

- **Temperature drives the ranking.** Remove it and the best 1% almost completely changes (Mars: 1% overlap). Remove terrain and most of the ranking survives.
- **Composition adds almost nothing** on the Moon (96% overlap without it). This matches its known weakness: Lunar Prospector cells are about 60 km wide, and Earth's values come from a rock-class lookup.
- **Terrain finds different places from temperature.** Terrain alone puts Mauna Loa at 70% of its cells in the best 1% (Moon). Temperature alone puts the Atacama at 59% and Qaidam at 65%. The full model is mostly the temperature answer.
- **Validation by variant.** On the Moon, terrain alone validates best (latitude-matched p = 0.004): the Apollo sites were picked for their surface, not their climate. On Mars, temperature alone validates best (mean percentile 13 for the climate subset). Terrain alone does not beat chance on Mars sites.

## 3. Why the chance test fails (not part of the fair presentation)

The test draws 1,000 random patches **on the Moon or Mars**, the same size and in the same latitude band (±2°) as the target. It then asks whether the real target's best Earth match is closer than the random patches' best matches. So it tests whether *this target* is more Earth-like than its neighbours. It does not test whether the engine beats random guessing.

The Artemis III regions are less Earth-like than their neighbours, for a reason that follows from how NASA chose them:

| target | p | target spread / random-patch spread | terrain percentile in its latitude band (slope, roughness 42 km, TPI 7 km) |
|---|---|---|---|
| Peak near Cabeus B | 0.99 | 4.20 / 2.18 | 99, 92, 99 |
| Malapert Massif | 0.99 | 3.94 / 2.01 | 96, 94, 96 |
| Nobile Rim 1 | 0.97 | 4.16 / 2.12 | 95, 98, 86 |
| Slater Plain | 0.72 | 1.90 / 2.04 | 46, 42, 85 |

NASA picked peaks and rims for sunlight and a line of sight to Earth. They are steeper, rougher and higher than almost everything around them, and much more varied inside. The score is a cell's mean distance to every cell of the target, so a varied target sits far from every single place on Earth. The most extreme sites (Malapert, Cabeus B, Nobile Rim 1) have the highest p; the one plain (Slater) has the lowest. Mars zones were picked for water history and landing safety, not for being Earth-like, and give p between 0.09 and 0.82.
