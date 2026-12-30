# Paper analyses: summary

Full tables: `analyses.md` (machine-readable `analyses.json`; rerun 16 December 2026 after the Moon temperature fix, §10). The 9 December tables `analyses_moon.md` / `analyses_mars.md` are kept for the record. Script: `paper/analyses.py` (seed 20261209). Run on 9 December 2026 against the finished engine, with nothing in the engine changed. Main ranking system (`all_variables`); Mars zones use their primary construction (terrain + thermal, no composition).

Rank percentile: 0 = best cell on Earth, 50 = chance.

## 1. Independent validation: do published analog sites rank well?

The engine was never given these sites. Site lists were fixed before results were seen.

| body | site set | n | mean percentile | p vs random land | p vs latitude-matched land | sites in best 10% |
|---|---|---|---|---|---|---|
| Moon | lunar analog sites (Apollo training etc.) | 9 | **25.2** | 0.004 | 0.047 | 44% |
| Mars | all Mars-tagged USGS/catalogue sites | 34 | **31.2** | 0.0001 | 0.0015 | 41% |
| Mars | climate/terrain subset (desert, polar, permafrost...) | 10 | **17.0** | 0.0003 | 0.004 | 60% |
| both | impact craters, no body given (contrast set) | 177 | 46–49 | n.s. | n.s. | ~5% |

- **Moon:** Cinder Lake Crater Field (3.1), Meteor Crater (3.3), Black Point Lava Flow (3.5) and Mauna Kea / PISCES (4.2) all fall in Earth's best 5%. Sites chosen for impact history (Ries, Sudbury, Haughton) do not, as expected: the engine cannot see shock geology.
- **Mars:** Atacama (1.2), Beacon Valley (1.3), Qaidam (1.7), Dry Valleys (2.0), Namib (3.7) top the list. Sites chosen for mineralogy or biology (Rio Tinto, Pilbara, Jaroso, Tenerife) do not.
- **Latitude-matched null.** It asks whether the sites still win against random places at the *same* latitude. For Mars, yes (p = 0.0015). For the Moon it is borderline on the full model (p = 0.047; it was 0.051 before §10, and repeat runs move it by about ±0.005, so read it as "about 0.05") but strong on terrain alone (p = 0.004, see 2).
- **Craters** do not rank on the full model. A 6–7 km cell cannot resolve most of them. This shows the result is not something any list of famous places would get.

## 2. Ablation: which variables drive the ranking?

Jaccard overlap of each variant's best 1% with the full model's best 1%, median over targets:

| variant | Moon (9) | Mars (6) |
|---|---|---|
| without composition | 0.97 | (not in model) |
| without terrain (= thermal ± composition) | 0.47 | 0.79 |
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
| Peak near Cabeus B | 0.99 | 4.22 / 2.19 | 99, 92, 99 |
| Malapert Massif | 0.99 | 3.96 / 2.03 | 96, 94, 96 |
| Nobile Rim 1 | 0.95 | 4.22 / 2.15 | 95, 98, 86 |
| Slater Plain | 0.62 | 1.92 / 2.05 | 46, 42, 85 |

NASA picked peaks and rims for sunlight and a line of sight to Earth. They are steeper, rougher and higher than almost everything around them, and much more varied inside. The score is a cell's mean distance to every cell of the target, so a varied target sits far from every single place on Earth. The most extreme sites (Malapert, Cabeus B, Nobile Rim 1) have the highest p; the one plain (Slater) has the lowest. Mars zones were picked for water history and landing safety, not for being Earth-like, and give p between 0.09 and 0.82.

## 4. Moon or Mars? (added 14 December 2026)

Full write-up: `moon_vs_mars.md` (script `paper/moon_vs_mars.py`).

- **About half of Earth's best places are shared.** 53.3% (was 51.7% before §10) of the best 1% by Mars score is also in the best 1% by Moon score (chance 1%). These are cold, high, dry places that suit both.
- **The rest separates the way the literature expects.** Hawaii is Moon-only (21% vs 0%; 23% before §10). The Dry Valleys are Mars-only (1% vs 11%). Moon-leaning ground is mostly cold desert; Mars-leaning ground is mostly tundra and high mountain.
- **The six Mars zones look almost identical to the engine.** Their best-1% sets overlap at 0.90 (median Jaccard).

## 5. Checks inspired by the literature (added 14 December 2026)

Each check was run while reading a paper. The full discussion is in that paper's entry in `Literature/01_SUMMARIES_AND_QA.md`. Scores are median percentiles over the targets: **0 = the best place on Earth, 100 = the worst.** Filters: pass / fail / unknown.

| Paper (entry) | What we checked | Result |
|---|---|---|
| Navarro-González 2003 (7) and Azua-Bustos 2022 (8), Atacama | Where do our Mars top sites sit, and do they pass the hyper-arid filter? | All six Mars #1 sites are at the same Altiplano cell (18.13°S 69.21°W), which **fails** hyper-arid (aridity index 0.29). A true hyper-arid core cell (22.79°S 69.61°W, AI 0.001) ranks 3rd–7th. Yungay passes. |
| Xiao 2017 (9), Qaidam | Is Qaidam Moon-like or Mars-like for us? | Share of the Qaidam box in Earth's best 1%: **Moon 69.1%, Mars 15.2%**. Dalangtan fails aridity (0.0307) and UV; the salt filter reads "unknown". |
| Marchant & Head 2007 (10), Dry Valleys | Do the three microclimate zones rank for Mars? | Mars: Beacon Valley 1.2, Explorers Cove 1.7, Howard Glacier area 2.0, Wright Valley 1.8. Moon: 18–46. Only 8–22 scored cells per site. |
| Arvidson 2017 (11), Gale wheel damage | Does our Gale thermal inertia match the paper, and where do rover test sites rank for Gale? | Gale TES TI median 254 (p10–p90 187–335) vs the paper's about 200–330. JPL Mars Yard 10.1, Dumont Dunes 52.6, Death Valley 91.1, Altiplano 0.0. |
| Arvidson 2017 (11), rocky ground | Can a global "bare rock" map be a filter? | **Rejected.** GLC_FCS30-2020 class 201 covers 1.3% of bare ground in the 0–30°W part and is missing from rocky Sahara plateaus and Iceland (VARIABLES.md B42 addendum). |
| Meng 2025 (12), Qaidam deep learning | Where do the paper's four Qaidam sites rank? | All four are in Earth's best 3% for Mars (1.5–2.6); three score even better for the Moon (0.1–2.3). |
| Sanganeria 2026 (13), image texture | Recompute the paper's Table 2; rank its 10 sites in our engine. | Table 2 is exactly the similarity score 1/(1+d) on two features, so **higher = more similar**, the opposite of the paper's label; read correctly, Devon Island is #1. Rank agreement with our engine for the same 10 sites: Spearman **+0.15 (Moon), −0.15 (Mars)**. |
| Williams 2007 (14), novel climates | Re-read our existing chance test against Williams' "no-analogue" question. | The chance test asks whether a target is more Earth-like than random patches **on its own body**; it is not Williams' question. No target is (Mars p 0.13–0.79, Moon p 0.71–0.99). |
| Fitzpatrick & Dunn 2019 (15), sigma dissimilarity | **Could an Earth cell pass as one more cell of the target?** σ uses the target's own spread as the ruler (script `paper/sigma_dissimilarity.py`, results `sigma_dissimilarity.json`). | Best Earth cell: Gusev 9.5σ, Gale 10.0σ, Jezero 15.2σ, Deuteronilus 18.4σ, Meridiani 20.0σ, Erebus and Mons Mouton Plateau over about 38σ. **No Earth cell is within 4σ of any target.** Control (Yungay 25 km patch, own 60 km removed): best 0.0σ, 463 cells within 2σ. 8 of 9 Moon regions have too few cells (5–15) to estimate a 12-variable spread. |
| Mahony 2017 (16), sigma with Mahony's own truncation (drop directions with variance < 0.01) | Does Mahony's recipe make σ work for the small Moon regions? (script `paper/sigma_mahony.py`, results `sigma_mahony.json`) | Mars: the same as entry 15 (Gale 10.1σ, Gusev 10.4σ, the rest 15.8–20.1σ or too far to compute; none within 4σ). Moon: computable now, but **not trustworthy**. With 5–7 cells only 4–6 directions are kept, and the rest are ignored. Slater Plain's best match is in northern Luzon at 6.0σ; Mons Mouton gets 10 cells within 4σ on the Commander Islands. Control: Yungay with 49 cells has 1,077 cells within 4σ; Yungay with 4 cells (Moon-region size) has 18,803. **σ needs many more cells than variables; the Moon regions are too small.** |
| Meyer & Pebesma 2021 (17), area of applicability (AOA) | Is any Earth cell inside a target's own range? Nearest target cell ÷ the target's own mean spread, with the box-plot threshold from leave-one-out and 5 spatial folds (script `paper/aoa_meyer.py`, results `aoa_meyer.json`) | **0 Earth cells inside the AOA for all 15 targets.** Best Earth place ÷ threshold: Mars 3.3× (Gale, Deuteronilus) to 18× (Erebus), all at the Altiplano; Moon 2.4–3.9× (Atacama/Puna, Mauna Kea, western Tibet). Unlike σ it works on the small Moon regions and gives sensible places. Control: Yungay 25 km → 33,845 Earth cells inside; Yungay 4 cells → 335. A nearest-distance ranking vs our mean-distance ranking: Spearman 0.97–0.998 (Mars), 0.95–0.995 (Moon); best-1% overlap 0.77–0.96 (Mars), 0.40–0.84 (Moon). |
| Grenier et al. 2013 (18), choice of dissimilarity metric | Does the distance formula change the best places? Four metrics on every Earth cell: mean (engine), centroid (SED), ZAE-style mean log distance, nearest (script `paper/metric_choice.py`, results `metric_choice.json`) | Best-1% overlap mean/centroid/ZAE: 0.98–1.00 (Mars), 0.90–0.996 (Moon); mean vs nearest: 0.77–0.96 (Mars), 0.41–0.84 (Moon). The engine's mean is the most "representative" metric for all 15 targets. For comparison, all_variables vs earth_reachable_only overlap 0.00–0.02 (Mars), 0.02–0.23 (Moon): **variables and weights matter far more than the metric**. Balance: in the best 1%, the worst group's percentile averages 33–78 (Mars) and 45–56 (Moon) for every metric, so the top places compensate on terrain with temperature. |
| Wang 2003 (19), Shazam: a damaged query | Do the same best places come back when the target is damaged? Keep 50% or 10% of the cells, add noise of 0.1 or 0.3 Earth sd, or remove one variable; best-1% overlap with the undamaged ranking on 300,000 Earth cells (script `paper/degraded_query.py`, results `degraded_query.json`) | Rebuild check 0.991–0.999. **Robust to data damage:** 10% of cells → 0.97–0.997 (Mars), 0.75–0.91 (Moon); noise 0.3 sd → 0.995–0.998 (Mars), 0.96–0.99 (Moon). **Fragile to the temperature variables:** remove mean temperature → 0.03–0.11 (Mars), 0.24–0.46 (Moon); remove the daily range → 0.05–0.16 (Mars), 0.003–0.23 (Moon); seasonal range (Mars) → 0.40–0.52. Any one terrain variable → 0.90–0.996 (Mars), 0.55–0.99 (Moon). **SiO₂ or FeO → 0.97–0.985: composition barely affects the Moon ranking.** |
| George et al. 2026 (20), Artemis III regions | Do our ~7 km Moon layers see NASA's "low slope" terrain-safety choice? Each region's mean layer value as a percentile among south-polar cells in its latitude band (script `paper/artemis_terrain.py`, results `artemis_terrain.json`) | **No, at our scale 8 of 9 regions are steeper and rougher than typical**: slope at the 65th–96th percentile (Slater Plain 38th). They are on **high, open ground**: TPI 7 km at the 61st–94th, sky-view at the 16th–56th (Slater Plain 78th), which fits NASA's sunlight and Earth-view needs. Landing-scale flatness (metres to hundreds of metres) is invisible to 7 km cells, so our analogues match the **regional setting, not the landing pad**. Region sizes: 256–441 km² (5–10 cells), Haworth 888 km² (15 cells), Mons Mouton Plateau 4,452 km² (90 cells). |
| Mazarico et al. 2011 (21), polar sunlight | (a) Do Mazarico's 50 best-lit south-polar spots fall in our regions? (b) What share of the year does Earth get the Sun, at most? (script `paper/illumination_check.py`, results `illumination_check.json`) | (a) 13 of 50 lie inside 3 regions: Malapert Massif 6 (best 81.8%), Nobile Rim 1 5 (best 86.0%, 6th on the south pole), Mons Mouton Plateau 2 (82.2%); de Gerlache Rim 2 has 5 within 4.7–6.5 km. The rest are at Shackleton and the 89.5°S ridge, not Artemis III regions. (b) Earth, flat horizon: **50.6–52.4% at every latitude**, against 79–89% for the lunar spots. **Sunlight is out of Earth's range and almost constant on Earth: SHOW on the Moon side, not RANK.** |
| Williams et al. 2017 (22), Diviner temperatures | Does our Diviner layer reproduce the paper, and what are our regions' temperatures? (script `paper/diviner_check.py`, results `diviner_check.json`) | Reproduced: equator max 392.0 K (paper 392.3), min 94.4 (94.3); >85° min 50.9 (50), max 208.1 (202); south − north max 11.0 K (about 11). Regions: max 212–277 K, min 47–69 K, level 112–153 K as a true time-average (132–173 K as the old midrange), daily range 160–212 K; local-time coverage 75–96 of 96. The sunniest regions (Malapert, Nobile Rim 1, Mons Mouton Plateau) are the warmest. **The old midrange was about 25 K above the true time-mean** (pole 129.5 vs 104 K; equator 243 vs 215.5 K). Since §10 (VARIABLES.md §B44) the layer is the true time-average: pole 106.7 K, equator 217.0 K. |
| Golombek et al. 2012 (23), MSL landing site | Do our Mars layers agree with MSL's thermal and albedo numbers? Layers turned back into kelvin; rough coldest/warmest = level ∓ half the daily range ∓ half the seasonal range; TES albedo (script `paper/msl_criteria_check.py`, results `msl_criteria_check.json`) | **Gale: −109 to +2 °C from our layers vs about −100 to +10 °C in the MSL design study**, within about 10 K from independent data. Rover zones −102…−125 to −4…+11 °C (rover design −120 to +40 °C); the 39°N human zones −137 to −146 °C, which is why MSL kept to ±30°. Albedo 0.13–0.25, all under MSL's 0.25 load-bearing rule; Gale 0.234, Gusev 0.248 and Erebus 0.245 are near it. Seasonal range 17–26 K near the equator, 56–58 K at 39°N. |
| Górski et al. 2005 (24), HEALPix | What does the equal-area grid buy us, especially at the Moon's south pole? Cell sizes per body; cell shape (longest ÷ shortest diagonal) by latitude; comparison with a 0.5° latitude-longitude grid (script `paper/healpix_check.py`, results `healpix_check.json`) | Cells 40.5 / 45.9 / 48.2 km² (side 6.4 / 6.8 / 7.0 km) on Earth / Mars / Moon, all exactly equal within each body. HEALPix shape ratio 1.18 at the equator, 1.4–1.6 at 80–89°S, worst 1.8 at 45°. A 0.5° latitude-longitude cell is 11× stretched at 85°S, 19× at 87°S and about 200× at 89.75°S, with 5–9% of the equatorial area at 85–87°S: ranking on it would over-count polar cells 10–250 times. Say "equal-area", not "regular". |
| Dormann et al. 2013 (25), collinearity | Dormann's diagnostics (\|r\| ≥ 0.7, VIF, condition number) on our full variable sets, before and after whitening, and whether correlations differ between Earth and the body (script `paper/collinearity_check.py`, results `collinearity_check.json`) | Before whitening: largest \|r\| 0.99 (slope × roughness 10.5 km on all three bodies), 15–20 pairs ≥ 0.7, VIF up to 256, **condition number 46.6–46.7 on Earth** (Moon 36.9, Mars 41.6). **After whitening: condition number 5.6 (Moon set) and 5.8 (Mars set)**, below Dormann's trouble level of 10; leftover \|r\| ≤ 0.76 is between groups (whitening is per group). Terrain correlations are the same on all bodies (median difference 0.07–0.11), but **Moon temp_level × temp_range_diurnal 0.46 on Earth vs 0.98 on the Moon** (0.99 before §10; Moon VIF of the two 65 → 23), Mars SiO₂ × FeO 0.13 vs −0.95, Mars diurnal × seasonal 0.00 vs −0.74. The VIF limit of 5 (VARIABLES.md §B8) would have rejected most terrain variables (VIF 15–256); whitening absorbs them instead. |
| Uktamov 2026 (26), Tashkent heat risk (own preprint) | Which variable group carries our distance? Share of each Earth cell's squared whitened distance to the target centre, by group; primary construction, all_variables (script `paper/group_share_check.py`, results `group_share_check.json`) | **Thermal is 17% (Moon) / 27% (Mars) of the variables but carries 74–97% (Moon) and 94–100% (Mars) of the distance**; best 1%: 77–96% and 93–99% (Moon 73–97% / 76–96% before §10). Terrain 3–26% Moon (most for Nobile Rim 1, Cabeus B, Malapert; least Slater Plain 3%), 0–7% Mars. Moon composition 0%. Mirrors the preprint's "equal weights, one component carries 63% of the variance". Squared distance slightly exaggerates the dominant group relative to the engine's unsquared mean. **In the earth_reachable_only system** (temp_level and temp_range_diurnal removed for all 15 targets) terrain carries 96–100% (Moon) and 65–98% (Mars, best 1%: 78–95%); Mars seasonal range 2–35% (best 1%: 5–22%). |

**What the checks say together:**
- **Our engine agrees with the field on where analogues are.** The Atacama, Qaidam, the Dry Valleys and published rover test sites rank high.
- **Even the best Earth places are not true twins.** By the strictest standard in the climate-analogue literature (σ > 4 = novel), every target has no analogue on Earth.
- **The ruler changes the winner.** Under σ, the best Mars matches are ice-free Antarctic cells (77–85°S). Under our ranking, they are the Atacama and the Altiplano.

## 6. Why temperature drives the ranking, and what equal weights would change (added 14 December 2026)

Script `paper/group_weights.py`, results `group_weights.json`. Main system, primary construction, all 15 targets. The question came from Sherozbek while reading entry 15.

**Temperature carries almost all of the distance.**

| | Mars zones | Moon regions |
|---|---|---|
| Share of the distance carried by temperature at Earth's best 1% | 93–99% | 76–96% |
| How closely the full ranking follows a temperature-only ranking (Spearman) | 0.95–0.96 | 0.91–0.98 |
| Same, terrain-only ranking | −0.05 to 0.28 | 0.21–0.42 |
| Composition's share (Moon) | — | 0.1% |

**Why.** Every target is outside Earth's range on temperature, by a lot:
- daily swing: Mars 78–100 K and Moon 160–210 K, against an Earth maximum of 44 K;
- mean temperature: Mars 199–223 K and Moon 113–153 K (131–172 K before §10; region means), against an Earth minimum of 232 K.

Measured in Earth's typical differences, that gap is many steps wide. In a straight-line distance, one very large gap swamps the others: an Earth place gains much more by being a bit colder than by matching the target's terrain.

**Alternatives, compared with the current ranking.** Overlap is the Jaccard of the best 1%; 1 = identical.

| Alternative | Mars overlap | Moon overlap |
|---|---|---|
| Equal group weights (each group divided by its own typical distance) | 0.97–0.99 | 0.62–0.92 |
| Temperature only | 0.72–0.80 | 0.26–0.78 |
| No temperature (terrain, plus composition for the Moon) | 0.00–0.02 | 0.02–0.23 |

- **Equal weights change almost nothing.** Temperature dominates because the gap is huge, not because its weight is high, so rebalancing the weights doesn't fix it.
- **Dropping temperature changes almost everything.**

**Landmarks** (median percentile over targets; 0 = best):

| Site | Mars now | Mars without temperature | Moon now | Moon without temperature |
|---|---|---|---|---|
| Altiplano (Mars #1 cell) | 0.0 | 85.4 | 0.1 | 9.7 |
| Yungay | 1.2 | 9.4 | 0.6 | 7.9 |
| Beacon Valley | 0.6 | 91.1 | 11.0 | 18.7 |
| Dalangtan | 3.6 | 18.6 | 3.6 | 29.4 |
| Mauna Kea | 94.1 | 100.0 | 1.4 | 86.2 |
| Askja, Iceland | 4.7 | 90.5 | 44.4 | 9.8 |

**Reading.** The famous Mars analogues rank high in the main system mainly because they are cold, high and have big daily temperature swings. On terrain alone, most of them fall to the bottom half.

**Terrain redundancy, measured on Earth.**
- The 8 terrain variables carry about **2 independent signals**: ruggedness (71% of their variation) and hill-versus-valley position (23%). The effective count is 1.8.
- Variance inflation factors run from 4 (TPI) to 260 (roughness at 10.5 km).
- Whitening counts the shared information once. But it gives the two small leftover directions (2.7% and 1.9% of the variation) the same weight as the main ruggedness signal, and four more directions sit at the 0.10 floor.

## 7. Separate spaces, then merge: Sherozbek's design (tested 14 December 2026)

Script `paper/merge_variants.py`, results `merge_variants.json`. Same validation site lists, nulls and seed as §1.

**Variants.**

| Variant | What it does |
|---|---|
| current | One space with all variables (the engine as it is). |
| groups_8 | Terrain (8), thermal and composition are each scored in their own space and turned into an Earth percentile. The final score is the mean of the group percentiles. |
| groups_lean | The same as groups_8, with terrain cut to 3 variables (slope, roughness_42km, tpi_7km): one per measured terrain signal, all with VIF ≤ 5. Moon: 7 variables. Mars: 6. |
| variables_lean | Every lean variable scored alone; the final score is the mean of the variable percentiles. |

**Balance.** How strongly the final ranking follows each group (median Spearman):

| | Moon terrain / thermal / composition | Mars terrain / thermal |
|---|---|---|
| current | 0.35 / **0.94** / −0.01 | 0.15 / **0.96** |
| groups_8 | 0.61 / 0.58 / 0.53 | 0.71 / 0.71 |
| groups_lean | 0.61 / 0.56 / 0.56 | 0.73 / 0.73 |
| variables_lean | 0.61 / 0.28 / 0.50 | 0.49 / 0.37 |

Merging groups gives every group an equal say. The best 1% changes a lot: overlap with current is 0.10–0.17 for the Moon and 0.00–0.17 for Mars.

**Validation.** Mean percentile of the published sites; 50 = chance. p is for latitude-matched land.

| | Moon sites (9) | Mars, all sites (34) | Mars, climate subset (10) |
|---|---|---|---|
| current | **25.9** (p 0.045) | 31.1 (p 0.0015) | **17.0** (p 0.002) |
| groups_8 | 31.0 (p 0.12) | 38.0 (p 0.016) | 29.4 (p 0.024) |
| groups_lean | 32.6 (p 0.24) | **30.7 (p 0.0006)** | 23.2 (p 0.010) |
| variables_lean | 32.6 (p 0.17) | 40.2 (p 0.21) | 40.8 (p 0.13) |

**Reading.**
- **Merge per group, not per variable.** Scoring each variable alone is worst on every site list.
- **Cutting terrain to 3 variables helps.** groups_lean beats groups_8 on Mars (30.7 against 38.0).
- **groups_lean matches the current model on all Mars sites** (30.7 against 31.1, with a stronger latitude test). It is weaker on the climate subset, because the Dry Valleys drop (Beacon Valley 0.7 → 44.7).
- **It is weaker for the Moon:** Meteor Crater drops from 2.9 to 20.1.
- **The published sites were themselves picked largely for cold, dry climate,** so they reward a temperature-led model. Validation cannot settle the choice on its own.
- **Best places under groups_lean:**
  - Moon: the Puna de Atacama (about 23.6°S 68.0°W) and the southern Tarim–Kunlun edge (about 37.7°N 87°E).
  - Mars: the Bolivian–Chilean Altiplano and southern Peru (16–22°S).

## 8. How much do the group weights matter? (tested 14 December 2026)

Script `paper/weight_sensitivity.py`, results `weight_sensitivity.json`.

**Setup.**
- Design: the separate-spaces design of §7 with lean terrain (slope, roughness_42km, tpi_7km).
- Score: the rank of (Σ weight × group percentile).
- Weights sum to 1, and every group keeps at least 0.1.
- Moon: all 36 combinations of terrain / thermal / composition on a 0.1 grid. Mars: 9 terrain / thermal splits.
- Same validation lists, nulls and seed as §1.

**Stable core.** These cells are in a target's best 1% under every weight set.

| | Share of the best 1% that never leaves | Where the core lies (2° boxes found in most targets) |
|---|---|---|
| Moon (9) | 15–19% | western Tibet (about 34°N 80°E); southern Tibet (28–30°N 92°E); Gobi–Altai, Mongolia (46°N 94–96°E); Puna de Atacama (22–28°S 68°W); southern Peru (14–16°S 72–74°W) |
| Mars (6) | 11–30% | Qaidam (38°N 90–96°E); Atacama, Puna and Altiplano (20–26°S 66–70°W); western Tibet (32°N 80°E); Yemen highlands (16°N 46°E) |

**Validation against weights.** Mean percentile of the published sites; 50 = chance.

| Mars | all 34 sites | climate subset (10) |
|---|---|---|
| terrain 0.1 / thermal 0.9 | **26.8** (p_lat 0.0001) | **13.9** (p_lat 0.0003) |
| 0.3 / 0.7 | 27.6 | 17.0 |
| 0.5 / 0.5 | 30.7 | 23.2 |
| 0.7 / 0.3 | 35.8 | 32.5 |
| 0.9 / 0.1 | 41.1 (p_lat 0.11) | 41.6 (p_lat 0.37) |
| *current one-space model, for comparison* | *31.1* | *17.0* |

| Moon (9 sites) | mean percentile | p_lat |
|---|---|---|
| best: terrain 0.6 / thermal 0.3 / composition 0.1 | **23.9** | 0.026 |
| 0.5 / 0.3 / 0.2 | 26.1 | 0.057 |
| 0.4 / 0.4 / 0.2 | 26.6 | 0.082 |
| equal | 32.6 | 0.24 |
| composition 0.6–0.8 | 52–60 (chance) | 0.85–0.94 |
| *current one-space model, for comparison* | *25.9* | *0.045* |

**Landmarks.** Median percentile over targets, lowest to highest across all weight sets:

| Site | Moon | Mars |
|---|---|---|
| Altiplano | 0.7–31 | **0.1–1.9** |
| Yungay | 0.4–10.6 | 1.5–17.6 |
| Dalangtan | 0.9–17.9 | 2.2–11.7 |
| Mauna Kea | **0.3–8.6** | 5.2–95.7 |
| Meteor Crater | 5.0–77.5 | **3.0–6.2** |
| Beacon Valley | 10–38 | 5.0–90.3 |
| Askja | 24–83 | 9.4–87.7 |

**Reading.**
1. **Weights move the answer a lot.** Only 11–30% of the best 1% survives every weighting.
2. **What survives is the high, cold, dry plateaus:** Tibet, Qaidam, the Atacama, Puna and Altiplano, and the Gobi–Altai. These are the robust claims.
3. **The published sites reveal the field's own weights.**
   - Mars analogue sites match best when thermal dominates (0.7–0.9). The field picks Mars analogues mostly for climate.
   - Lunar sites match best when terrain dominates (0.5–0.6) and composition is low. The field picks lunar sites mostly for terrain.
   - These are "revealed" weights. Fitting weights to the validation sites would make that validation circular, so any weights chosen this way must be tested on sites held back.
4. **Composition-heavy weights rank the lunar sites at chance level.** The composition layers do not separate known lunar analogues from ordinary land.

## 9. Fair check of the "revealed" weights: choose on some sites, test on the others (15 December 2026)

Script `paper/weight_crossval.py`, results `weight_crossval.json`. Site and null-pool scores are in `weight_crossval_scores.npz`.

**Method.**
- Design and weight sets: the separate-spaces design and weight sets of §8.
- **Train:** pick the weight set with the best mean percentile on a random half of the published sites.
- **Test:** score the other half with those weights.
- Repeated 2,000 times, plus leave-one-out (choose on all sites but one; test the one left out).
- The current one-space model and equal weights are scored on the same held-out sites.

| | Weights chosen most often | Held-out mean percentile: chosen / equal / current | Chosen beats current (half splits) | Held-out latitude-matched p < 0.05 |
|---|---|---|---|---|
| Moon (9 sites; 4 train, 5 test) | terrain 0.5 / thermal 0.4 / composition 0.1 (32%), then 0.6 / 0.3 / 0.1 (31%); composition is 0.1 in all top five | **25.6** / 37.0 / 25.2 | 47% (a tie) | 22% of splits (median p 0.15) |
| Moon, leave-one-out | 0.5 / 0.4 / 0.1 (56%), 0.6 / 0.3 / 0.1 (44%) | **24.7** / 37.1 / 25.2 | — | — |
| Mars (34 sites; 17 / 17) | terrain 0.1 / thermal 0.9 (58%); thermal ≥ 0.8 in 79% | **28.1** / 30.6 / 31.0 | **82%** | **90%** of splits (median p 0.0045) |
| Mars, leave-one-out | 0.1 / 0.9 (76%) | **28.3** / 30.7 / 31.1 | — | — |

*Moon rows rerun 16 Dec 2026 after §10; before it the top choice was 0.6 / 0.3 / 0.1 (35%), held-out 25.9 / 37.2 / 25.8.*

**Reading.**
1. **The revealed weights hold up on sites that played no part in choosing them.** They are stable from split to split.
2. **Mars:** held-out sites do better with chosen weights (thermal 0.8–0.9) than with the current model, by about 3 percentile points, in 82% of splits.
3. **Moon:** chosen weights (terrain-led or terrain-equal, composition low) tie with the current model and clearly beat equal weights (25.6 against 37.0). Nine sites are too few for a strong test: the median p is 0.15.
4. **Composition gets the minimum weight in every split.** This repeats §8: the composition layers do not help identify known lunar analogues.
5. **Caution:** several published sites sit close together, for example several Atacama entries. A split can put neighbours on both sides, which flatters the test a little.

## 10. The Moon's temperature level is now a true daily average (15 December 2026, VARIABLES.md §B44)

**What changed.** The Moon's `temp_level` was the midpoint of the hottest and coldest values, (max + min) / 2. It is now the true average over the 96 time-of-day slots of Diviner, as Earth (average of 4 MODIS overpasses) and Mars (average of 12 model times) already were. All three bodies now carry ground-surface temperature, built the same way.

**Check against the literature (Williams et al. 2017).** Equator: new 217.0 K, paper 215.5 K, old midpoint 243.2 K. Poleward of 85°: new 106.7 K, paper 104 K, old 129.5 K. Across the Moon the old midpoint was 24.3 K too warm (median). The nine Artemis III regions (mean over each region's cells) move from 131–172 K to 113–153 K.

**Effect on the results** (script `paper/b44_compare.py`, `results/b44_compare.json`; runs rerun with `engine/run_all.py moon`):

| | all_variables | earth_reachable_only |
|---|---|---|
| Rank correlation of every Earth cell, old vs new | 0.998–0.9997 | 1.0 (identical) |
| Share of Earth's best 1% kept | 94–97% | 100% |
| Thermal share of the distance | +0.2 to +1.0 points (for example Haworth 85.4 → 86.4%) | not used |
| Chance-test p values | 0.62–0.99 (old 0.71–0.99); none significant | unchanged |
| Best site | same place for all 9 targets (within 0.5°) | unchanged |
| Atacama control | passes (p = 0.001) | fails as before (p = 0.11) |

Known analogue regions, share inside the best 1% (median of 9 targets, old → new): Atacama and Altiplano 64.2 → 63.8%, Qaidam 69.1 → 69.7%, Hawaii 25.3 → 23.7%, Dry Valleys 2.0 → 3.0%, Iceland 0 → 0%. (`runs/known_regions.json` was not rewritten: the script also needs the Mars full-resolution rasters, which are not on disk.)

**Plain answer.** The fix makes the Moon's numbers correct and the method consistent, and it changes no conclusion. The Moon regions were already colder than anywhere on Earth; making them about 20 K colder keeps the same cold, high, dry places on top. Earth's remaining weak point is that it has 4 samples a day, so its daily swing is somewhat too small; this is a stated limitation.

### (e) The dependent checks, rerun 16 December 2026

Every script that reads the Moon layers was rerun (old results kept in `cube/_work/before_B44/paper_results/`; number-by-number comparison with `paper/b44_diff_results.py`). §1, §2, §3, §4, §5 and §9 above now carry the new Moon numbers. Mars numbers did not change, except chance-test p values (see the last point).

| Check | What moved on the Moon |
|---|---|
| Validation (§1) | mean percentile 25.9 → 25.2; p vs random 0.005 → 0.004; latitude-matched p 0.051 → 0.047 |
| Ablation (§2) | without terrain 0.45 → 0.47; without composition 0.96 → 0.97; without thermal unchanged (0.10) |
| Moon or Mars (§4) | Moon–Mars best-1% overlap 0.30 → 0.31; shared share 51.7 → 53.3%; Hawaii 23 → 21% |
| AOA, metric choice, damaged query (§5) | ranges move by ≤ 0.03; no Earth cell enters any area of applicability |
| Collinearity (§5) | Moon temp_level × diurnal 0.99 → 0.98; their VIF 65 → 23; condition number 36.8 → 36.9 |
| Group shares (§5) | thermal 73–97% → 74–97% |
| Weight cross-validation (§9) | top choice 0.6 / 0.3 / 0.1 → 0.5 / 0.4 / 0.1 (the two were already 1st and 2nd); held-out 25.9 → 25.6 |
| Group weights, merge variants, weight sensitivity (§6–8) | landmark percentiles move by up to 5 points (largest: Beacon Valley and Haughton crater, both 4–5 points better, because they are the coldest landmarks); no reading in §6–8 changes. Their tables keep the 14 December values; current numbers are in the JSON files. |

**Random noise in the p values.** The chance tests draw random places. Rerunning changed the Mars p values too, although no Mars number changed (all sites: latitude-matched p 0.0015 → 0.0022; climate subset 0.0037 → 0.0026). The Moon's latitude-matched p crossing 0.05 (0.051 → 0.047) is the same size as this noise: report it as "about 0.05, borderline", not as a new result.

## 11. Like-for-like temperature: the Moon and Mars sampled at Earth's four times (16 December 2026)

Script `paper/temp_4times_check.py`, results `temp_4times_check.json`; alternative layers in `cube/_work/temp_4times/` (the cube is not changed). Answers must-do 3 of `Literature/reports/Methodology gaps audit.md`.

**Why.** Earth's temperature comes from 4 MODIS readings a day (about 01:30, 10:30, 13:30, 22:30 local solar time): level = their mean, daily swing = largest minus smallest. The Moon uses all 96 time slots of Diviner, Mars 12 model times. So the three bodies were not measured the same way. Here the Moon and Mars are read at the same 4 local times and built exactly like Earth (Mars: per season, then averaged; seasonal swing from the 4-reading daily means).

**What changes in the layers** (median over all cells):

| | Moon | Mars |
|---|---|---|
| Temperature level | +22.5 K | +8.6 K |
| Daily swing | −14.2 K | −5.5 K |
| Seasonal swing | — | +0.9 K |

Two of the four readings are in the warm part of the day, so a 4-reading level is warmer than a true average. Earth's level is built this way too, so Earth was being compared warm-against-cold-average: the like-for-like version is the fairer one. The swing shrinks because 4 fixed times miss the true peak and the coldest point before sunrise.

**What changes in the ranking** (all_variables; best-1% overlap with the current ranking):

| | Best-1% overlap | Rank correlation of all Earth cells | Best Earth cell unchanged |
|---|---|---|---|
| Moon (9 targets) | 0.65–0.94 (median 0.79) | 0.977–0.9996 | 6 of 9 (the other 3 move to a cell already in the old top 0.1%) |
| Mars (6 targets) | 0.96–0.98 (median 0.97) | 0.9985–0.9993 | 5 of 6 |
| Mars, earth_reachable_only | 0.53–0.99 (median 0.92) | 0.993–1.0 | 4 of 6 |

The Moon earth_reachable_only ranking uses no temperature, so it is identical.

**Does any target come within Earth's range?** No. Like-for-like Moon levels are 115–178 K (Earth's coldest 232 K); Moon swings 101–182 K (Earth's largest 44 K); Mars levels 208–234 K, swings 74–92 K. Meridiani's like-for-like level (233.7 K) now sits just inside Earth's coldest level, so Meridiani's out-of-range set could change under this construction (only its swing would stay outside).

**Plain answer.** Measuring all three bodies the same way does not change the main result: the same kinds of places lead, the Mars ranking is almost untouched, and every target stays outside Earth's temperature range. The Moon ranking moves more (about a fifth of the best 1% changes), because 4 fixed times capture the long, strange lunar day poorly. For the paper: keep the current layers as the main result, report this check as a robustness test, and say the Moon's top sites are less certain than the Mars ones.

## 12. The declared main validation test (16 December 2026)

Script `paper/validation_main.py`, results `validation_main.json`. Answers must-do 2 of `Literature/reports/Methodology gaps audit.md`. Declared in the script before it was run: **one primary test per body** (full model, all_variables, published site list, latitude-matched null, one-sided), the two corrected together with Holm; everything else secondary with Benjamini–Hochberg q values. Changes from §1: sites within 100 km merged into one cluster (n = clusters); null places use the same radius as the real site; 200,000 draws, p = (b + 1)/(m + 1); the pool of random places redrawn with 5 seeds (p range reported); bootstrap 95% interval, sign test, leave-one-cluster-out range.

| | Sites → clusters | Mean percentile (sites / clusters) | Bootstrap 95% | **Primary p (latitude-matched)**, 5 seeds | Holm | p vs random land (secondary) | Sign test |
|---|---|---|---|---|---|---|---|
| **Moon** | 9 → 7 (Cinder Lake, Meteor Crater and Black Point merged: all near Flagstaff) | 25.2 / **31.5** | 15.5–46.0 | **0.18** (0.171–0.178) | **0.18: not significant** | 0.047 (q 0.047) | 6 of 7 better than 50; p 0.06 |
| **Mars, all sites** | 34 → 32 (Dry Valleys + Beacon Valley; Reykjanes + Seltun) | 31.2 / 32.8 | 23.3–42.7 | **0.005** (0.0049–0.0058) | **0.010: significant** | 0.0003 | 21 of 32; p 0.055 |
| Mars climate subset (post hoc) | 10 → 9 | 17.0 / 18.7 | 6.5–32.5 | 0.004 | — | 0.0002 | 7 of 9; p 0.09 |

Leave-one-cluster-out: Moon 26.9–36.2, Mars 30.6–33.8.

**Plain answer.**
- **Mars passes the honest test.** The published Mars analogue sites rank better than random places at the same latitude, even after merging neighbours, correcting for two tests and redrawing the random pool (Holm p = 0.010 at worst 0.012).
- **The Moon does not.** Once the three Arizona sites near Flagstaff count as one place, the lunar sites are no better than random places at the same latitude (p ≈ 0.18). They are still better than random land anywhere (p ≈ 0.05, borderline), but that advantage is mostly latitude: the sites sit in the dry subtropics and high plateaus, which the engine favours for every target.
- **What the paper may say:** for Mars, "the engine ranks the analogue sites experts use above chance, beyond what their latitude explains"; for the Moon, "the lunar sites rank in Earth's better third (mean percentile 31, 95% interval 16–46), but not better than places at the same latitude; with 7 independent places the test has little power". The §1 Moon result (latitude-matched p ≈ 0.05) counted the Flagstaff sites three times and should not be quoted.
- **The p-value drift** across 5 random pools is small (Moon 0.171–0.178, Mars 0.0049–0.0058): the earlier ±0.005 most likely came from the single random stream shared across bodies in `analyses.py` (the Moon run changes how many random numbers are used before Mars), not from imprecision of the test.

### 12b. The Moon on terrain alone, same strict test (17 December 2026)

`python paper/validation_main.py terrain` → `validation_main_terrain.json` (12 min). Same sites, clusters, nulls, 200,000 draws and 5 pools as §12; only the whitened terrain columns are used (temperature and composition left out).

| | Clusters | Mean percentile (sites / clusters) | Bootstrap 95% | Latitude-matched p, 5 pools | vs random land | Sign test |
|---|---|---|---|---|---|---|
| Moon, terrain only | 7 | 25.2 / **29.8** | 14.4–45.1 | **0.022** (0.019–0.026) | 0.026 | 5 of 7; p 0.23 |

Cluster scores: Mauna Kea 0.6, Flagstaff group (Cinder Lake, Meteor Crater, Black Point) 9.0, Askja 12.0, Moses Lake 31.7, Sudbury 47.3, Ries 53.2, Haughton 54.7.

**How to read it honestly.** This test was not declared before §12 was run; it was chosen because the 9 December analysis already showed terrain alone validating best for the Moon. So it is **secondary**. Counted together with the two primary tests (Holm over three): Mars 0.015, Moon terrain 0.043 (0.053 with the worst of the 5 pools), Moon full model 0.18. So the Moon terrain result is **borderline at 0.05**, not a clear pass.

**Plain answer.** The lunar analogue sites are picked out by their terrain (Mauna Kea's lava summit, the Flagstaff lava and crater field, Askja), and less so once temperature is added. That fits why they were chosen: for their surface, to train astronauts and test hardware. The impact sites (Ries, Sudbury, Haughton) do not rank, as expected, because a 6–7 km cell cannot see shock features. With 7 independent places the evidence is suggestive, not strong. For the paper: "on terrain, the lunar sites rank better than places at the same latitude (p ≈ 0.02; borderline after correction for the number of tests)".

## 13. Terrain cut to 4 non-redundant variables (18 December 2026, VARIABLES.md §B45)

**What changed.** The 8 terrain variables overlapped heavily (slope × roughness 10.5 km r = 0.99). The rule, written down before computing: on Earth's 3.2 million reference cells, remove the variable with the highest variance inflation factor (VIF) until every terrain VIF is ≤ 5 (Dormann et al. 2013). Removed in order: roughness 10.5 km (257), roughness 5.25 km (87), roughness 21 km (36), slope (10). Kept: roughness 42 km, TPI 21 km, TPI 7 km, sky-view factor. Ranking dimensions: Earth–Moon 12 → 8, Earth–Mars 13 → 9, Mars without composition 11 → 7. The removed variables stay in the cube. (Correction, 18 Dec: they are **not** in the site descriptions, which list ranking variables only; §B45(e).) This is a change made after results were seen, so the paper must say so; the 13-variable model is kept as the comparison (`cube/_work/before_B45/`).

**Does the answer change? Mostly no for the main system, more for the contrast system.**

| | Moon (9 targets) | Mars (12 runs) |
|---|---|---|
| all_variables: whole-map agreement | Spearman median 0.998 (lowest 0.978) | old maps not saved; see next row |
| all_variables: best 1% overlap / old sites | Jaccard median 0.84 (lowest 0.55) | all 240 old listed sites still in the new best 0.4% |
| all_variables: same best site | 6 of 9 | 9 of 12 |
| earth_reachable_only: whole-map agreement | Spearman median 0.95 (lowest 0.76) | old sites still in the new best 0.11% |
| earth_reachable_only: best 1% overlap / nearby new sites | Jaccard median 0.53 (lowest 0.23) | 4–17 of 20 new sites within 100 km of an old one |
| earth_reachable_only: same best site | 1 of 9 | 3 of 12 |

Files: `paper/results/b45_compare.json` (Moon, whole maps), `paper/results/b45_compare_mars.json` (Mars, listed sites; the old Mars runs saved no rank maps).

**Declared validation (§12) rerun.**

| Test | 13 variables | 4 terrain variables |
|---|---|---|
| Mars, published sites (32 clusters), mean percentile | 32.8, p 0.005, Holm 0.010 | 32.0, p 0.003, Holm 0.006 — **passes** |
| Moon, published sites (7 clusters), full model | 31.5, p 0.18 | 31.7, p 0.18 — **fails, unchanged** |
| Moon, terrain only (secondary) | 29.8, p 0.022 | 30.2, p 0.025 |
| Moon terrain, Holm over three tests | 0.043 (worst pool 0.053) | 0.050 (worst pool 0.060) — **borderline** |
| Mars environment subset (post hoc) | 18.7, p 0.004 | 16.5, p 0.0015 |

**Collinearity after the cut.** Earth condition number before whitening: Moon pairing 4.0, Mars 5.4 (before the cut up to 46.7). After whitening: 1.4 and 1.7. Two terrain pairs still correlate at |r| 0.85 on Earth (roughness 42 km with sky-view, TPI 21 km with TPI 7 km); their VIFs are below 5, so the rule keeps them, and whitening removes the overlap (largest |r| after whitening 0.26 Moon, 0.37 Mars).

**Not rerun, kept as results of the 13-variable model:** §7 family merge, §8 weight sensitivity, §9 weight cross-validation (their scripts are built around the old 8-variable terrain list).

**Plain answer.** Removing four duplicate terrain measures barely moves the main ranking and slightly strengthens the Mars validation. The Moon conclusion is the same as before: the full model does not pick out the lunar analogue sites, and terrain alone is borderline. The contrast system (Earth-reachable only) moves more, because it has fewer variables left, so each removed one weighs more.
