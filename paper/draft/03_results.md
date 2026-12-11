# 3. Results

*Draft, 9 December 2026. Sources: `runs/*/output.json` (engine runs of 14 November 2026, main system `all_variables`), `paper/results/analyses_moon.md` and `analyses_mars.md` (validation and ablation, 9 December 2026). Place names are read from the coordinates of the best cell of each site. Check them on a map before submitting.*

The engine was run for all 15 targets under both ranking systems: 18 lunar and 24 Martian result sets (the Mars zones with and without composition). This section reports the main system, `all_variables`. For Mars it uses the full 100 km zones (terrain and temperature, 11 variables).

## 3.1 What no place on Earth reaches

For every target, two temperature variables lie outside the whole range of Earth's ice-free land (Table 4). No other variable is out of range for any target.

**Table 4. Variables outside Earth's range (target median vs. Earth's minimum–maximum).**

| Target | temp_level (K) | gap below Earth's coldest | temp_range_diurnal (K) | gap above Earth's largest |
|---|---|---|---|---|
| Haworth | 129 | 103 | 161 | 117 |
| Slater Plain | 127 | 105 | 174 | 130 |
| Mons Mouton | 145 | 87 | 169 | 125 |
| Nobile Rim 2 | 149 | 83 | 184 | 140 |
| de Gerlache Rim 2 | 153 | 79 | 180 | 136 |
| Peak near Cabeus B | 157 | 75 | 210 | 166 |
| Nobile Rim 1 | 161 | 71 | 200 | 156 |
| Mons Mouton Plateau | 164 | 68 | 192 | 148 |
| Malapert Massif | 181 | 51 | 210 | 166 |
| *Earth's range* | *232–314* | | *0.6–44* | |
| Meridiani Planum | 223 | 10 | 100 | 56 |
| Jezero crater | 220 | 12 | 82 | 38 |
| Gale crater | 219 | 13 | 84 | 40 |
| Gusev crater | 215 | 17 | 93 | 49 |
| Deuteronilus Mensae | 203 | 30 | 78 | 34 |
| Erebus Montes | 199 | 33 | 85 | 41 |

The Artemis regions are **51–105 K colder** than the coldest ice-free ground on Earth, and their day–night swing is **117–166 K larger** than Earth's largest. The Moon's temperature level is the midpoint of the daily maximum and minimum, which lies above the true average (Section 2.3.4), so these gaps are if anything understated. The Mars zones are much closer: **10–33 K** colder, with a swing **34–56 K** larger. The thermal group is the worst-matching group at every one of the 20 listed sites of every target.

## 3.2 Where Earth comes closest

Despite those gaps, the ranking is far from random: the same few regions lead for almost every target (Table 5, Figure 2).

**Table 5. The three best sites per target (centre of the best cell; Köppen class).**

| Target | Site 1 | Site 2 | Site 3 |
|---|---|---|---|
| Haworth | Altiplano, N Chile (20.3°S 69.0°W, BWk) | Mauna Loa summit, Hawaii (19.4°N 155.6°W, ET) | S Peruvian Andes (16.5°S 70.9°W, ET) |
| Slater Plain | Puna de Atacama (25.2°S 68.0°W, BWk) | Qaidam region (38.7°N 94.5°E, BWk) | S Peruvian Andes (16.3°S 71.0°W, ET) |
| Mons Mouton | Altiplano, N Chile (20.3°S 69.0°W) | Mauna Loa summit | S Peruvian Andes |
| Mons Mouton Plateau | Altiplano, N Chile (20.3°S 69.2°W) | Qaidam region (38.0°N 90.4°E, BWk) | Mauna Loa (19.3°N 155.7°W) |
| Nobile Rim 1 | Mauna Loa summit (19.5°N 155.5°W) | Peruvian Andes (15.3°S 72.9°W, ET) | Atacama (24.5°S 70.5°W, BWk) |
| Nobile Rim 2 | Puna de Atacama (25.2°S 68.0°W) | W Tibetan Plateau (35.5°N 79.6°E, ET) | W Tibetan Plateau (35.8°N 81.7°E) |
| de Gerlache Rim 2 | Puna de Atacama (25.2°S 68.0°W) | W Tibetan Plateau (36.2°N 82.7°E, ET) | W Tibetan Plateau (36.1°N 78.1°E) |
| Peak near Cabeus B | Mauna Kea summit (19.8°N 155.4°W, ET) | Mauna Loa summit (19.4°N 155.6°W) | S Peruvian Andes (16.6°S 70.9°W) |
| Malapert Massif | Mauna Loa summit (19.4°N 155.6°W) | Mauna Kea summit (19.8°N 155.4°W) | S Peruvian Andes (16.6°S 70.9°W) |
| All six Mars zones | Altiplano, Chile–Bolivia–Peru border (18.1°S 69.2°W, BSk/ET) | W Tibetan Plateau (35.2°N 80.7°E, EF) | W Tibetan Plateau (36.0°N 78.1°E) or Atacama (22.8°S 69.6°W; 25.2°S 68.8°W) |

> **Figure 2 (exists).** Global rank maps, best 1% and 5%: `runs/<target>__all_variables/rank_combined_global.png`. Show one lunar (Haworth) and one Martian (Jezero) map side by side.

Three patterns stand out:

1. **High, cold, dry, bare ground wins.** Every leading site is a high plateau or summit: the Altiplano and Puna (BWk/BSk cold desert, ET tundra), the western Tibetan Plateau, the Qaidam region, and the summits of Mauna Loa and Mauna Kea. These are the coldest ice-free places on Earth with the largest day–night swings: the closest Earth can come in the variables where it falls short.
2. **The steepest lunar targets go to Hawaii.** The three targets with the most extreme terrain (Peak near Cabeus B, Malapert Massif and Nobile Rim 1, all in the 92nd–99th percentile of slope and roughness for their latitude) put the volcanic summits of Mauna Loa and Mauna Kea first. The flatter targets (Slater Plain, Nobile Rim 2, de Gerlache Rim 2) put the Puna de Atacama first.
3. **The Mars zones barely differ from each other.** All six choose the same Altiplano site first. Under `all_variables`, a median 95% of one Mars zone's best 1% is shared with another's (Moon: 69%). Temperature, the variable furthest from Earth, sets most of the order. The differences between zones show only in the second ranking system, where they share a median of 0%.

Of the 300 sites listed over the 15 targets, 267 (89%) are "new candidates": no catalogued analogue site lies within 100 km of their best cell. The other 33 lie near catalogued sites: Kara-Kul (8 sites), Beacon Valley (7), Monturaqui crater in the Atacama (6), the Atacama Desert (5), Tenerife (4) and Kilimanjaro (3).

## 3.3 Validation: does the engine find the analogues experts use?

The engine was never given any analogue site. Table 6 compares published analogue sites with random places on Earth.

**Table 6. Mean rank of published analogue sites (0 = best on Earth, 50 = chance).**

| World | Site list | n | Mean rank | p, random land | p, same latitude | Sites in best 10% |
|---|---|---|---|---|---|---|
| Moon | lunar analogue sites | 9 | **25.9** | 0.005 | 0.051 | 44% |
| Mars | Mars-tagged USGS sites | 34 | **31.2** | 0.0001 | 0.0015 | 41% |
| Mars | climate/terrain subset | 10 | **17.0** | 0.0003 | 0.004 | 60% |
| Moon | impact craters (contrast) | 177 | 46.2 | 0.05 | 0.98 | 6% |
| Mars | impact craters (contrast) | 177 | 49.4 | 0.39 | 0.83 | 5% |

- **Mars.** The published Mars analogue sites rank well above chance, also against random places at their own latitude (p = 0.0015). The sites chosen for climate and terrain do best: Atacama Desert (rank 1.2), Beacon Valley (1.3), Qaidam Basin (1.7), Antarctic Dry Valleys (2.0) and Namib Desert (3.7) are all in Earth's best 4%. Sites chosen for mineralogy or life (Rio Tinto 58.9, Pilbara 61.2, Jaroso Ravine 69.6, Tenerife 99.3) do not rank. The engine has no variable for those properties.
- **Moon.** Four of nine lunar analogue sites are in Earth's best 4%: Cinder Lake Crater Field (3.1), Meteor Crater (3.3), Black Point Lava Flow (3.5) and Mauna Kea / PISCES (3.8). The sites chosen for impact history (Ries 59.1, Sudbury 50.3, Haughton 48.3) do not. With nine sites the full model is borderline against the latitude-matched null (p = 0.051). Terrain alone passes it clearly (p = 0.004, Section 3.4).
- **Craters.** The contrast list does not rank on the full model. A list of famous places is not enough to score well; the sites must share the properties the engine measures.

## 3.4 Ablation: which variables drive the ranking?

**Table 7. Overlap (Jaccard) of each variant's best 1% with the full model's, median over targets.**

| Variant | Moon (9 targets) | Mars (6 targets) |
|---|---|---|
| without composition | 0.96 | – (not in the model) |
| without terrain | 0.45 | 0.79 |
| without thermal | 0.10 | 0.01 |
| composition only | 0.01 | – |

**Table 8. Validation by variant (mean rank of sites; p against latitude-matched land).**

| Variant | Moon, lunar sites | Mars, all sites | Mars, climate/terrain subset |
|---|---|---|---|
| full | 25.9 (p = 0.051) | 31.2 (p = 0.0015) | 17.0 (p = 0.004) |
| terrain only | 25.2 (**p = 0.004**) | 54.9 (p = 0.76) | 56.6 (p = 0.76) |
| thermal only | 31.5 (p = 0.18) | 26.5 (**p = 0.0001**) | 13.1 (**p = 0.0006**) |
| composition only | 60.6 (p = 0.96) | – | – |

1. **Temperature carries the ranking.** Without it, the best 1% almost entirely changes (Moon 10% overlap, Mars 1%). Without terrain, most of it survives.
2. **Composition adds almost nothing** (Moon: 96% overlap without it), consistent with its coarse data (Section 2.3.5).
3. **Terrain and temperature find different places.** On the Moon, terrain alone puts 70% of Mauna Loa's cells in the best 1%, against 25% in the full model. Temperature alone puts 59% of the Atacama–Altiplano box and 65% of the Qaidam box there.
4. **The two worlds are validated by different variables.** The lunar analogue sites are recovered by *terrain* (p = 0.004): they were chosen for their surface (crater fields, lava flows, volcanic soil), not their climate. The Mars sites are recovered by *temperature* (p = 0.0001): cold, dry deserts are chosen as Mars analogues for their climate. Terrain alone does not recover the Mars sites. It does rank craters on Mars (mean 43.7, p = 0.0003 against random land), as expected: three of the six Mars zones are craters.

## 3.5 Five well-known regions

Table 9 repeats the original plausibility check, using rough boxes around five well-known analogue regions.

**Table 9. Share of each region's cells in Earth's best 1% (median over targets; chance 1%).**

| Region | Moon | Mars |
|---|---|---|
| Atacama and Altiplano | 64% | 51% |
| Qaidam Basin | 69% | 15% |
| Hawaii, Big Island (Mauna Loa) | 25% | 0% |
| Antarctic Dry Valleys | 2% | 11% |
| Iceland | 0% | 0% |

Iceland, a standard Mars analogue for volcano–ice interaction, never ranks. Its value lies in outcrop-scale geology, which a 6–7 km cell cannot describe, and its climate is mild and wet.

---

## Points for the discussion section (not written yet)

- **"Closest is not close."** Earth's best ground still misses the Artemis regions by 51–105 K. Every site is a partial analogue; the engine says *which part* holds (terrain) and which does not (temperature). This is Foucher et al.'s (2021) "functional analogue", made quantitative.
- **The validation shows the engine agrees with expert practice**, but for a reason worth stating: experts choose Mars analogues for climate and lunar analogues for terrain, and the engine recovers each through those variables.
- **New candidates.** The western Tibetan Plateau and the southern Peruvian Andes rank as highly as the Atacama but are not in the analogue catalogue. That is a concrete suggestion for future field work. Say that they are candidates and not validated sites.
- **Limitations:** 6–7 km cells (no boulders, soil or outcrops); Mars temperatures are modelled; Earth composition is a value per rock class; Earth's day–night swing is a lower bound (four overpass times); one year of MODIS; the validation lists are small (9 lunar sites) and biased toward accessible places; gravity, pressure and radiation are not compared.
- **The chance test** stays out of the paper, as decided. If asked, the explanation is in `paper/results/SUMMARY.md`.

## Figures to prepare

1. Pipeline diagram (Section 2.1).
2. The 15 targets on the Moon and Mars (`docs/figures/` has a figure of tested areas).
3. Rank maps for Haworth and Jezero (`runs/.../rank_combined_global.png`).
4. Bar chart: temperature gap per target (Table 4).
5. Validation: per-site ranks as a dot plot, Mars sites coloured by why they were chosen (climate vs. mineralogy/biology).
6. Ablation: grouped bars of Table 7.
