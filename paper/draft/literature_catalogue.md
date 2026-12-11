# Literature catalogue

*Compiled 11 December 2026. About 85 sources, grouped by theme. Each entry says **what it is** and **how this paper uses it**: as background, to justify a choice ("why we did"), or to explain an alternative we rejected ("why we didn't").*

How each source was checked:
- **F**: PDF in `Literature/`, read.
- **W**: found and checked by web search (title, journal, year; DOI where shown).
- **R**: already cited in the project's `SOURCES.md` / method specification.
- **?**: details incomplete. Open the source before citing.

Sections A–E support the **introduction and literature review**, F–K the **methodology**, and L the **evaluation and discussion**.

---

## A. What terrestrial analogues are and why they matter

| # | Source | What it says | Use in this paper |
|---|---|---|---|
| A1 | Preston & Dartnell (2014), *Int. J. Astrobiology* 13, 81–98 **F** | Reviews 33 analogue sites for Venus, Mars, Europa, Enceladus and Titan; judges each site's fidelity; calls for a global open database of analogues | Background; the gap (no systematic, quantitative selection) |
| A2 | Foucher et al. (2021), *Planet. Space Sci.* 197, 105162 **W** | Defines *functional analogues*: sites chosen for the properties that must be imitated, not as copies of a place | Framing: every Earth site is a partial analogue; our per-variable "agrees/differs" output makes that explicit |
| A3 | Dypvik et al. (2021), *Planet. Space Sci.* 208, 105339 **F** | PTAL: 102 terrestrial rock samples selected as Mars analogues, analysed by NIR, Raman, LIBS, XRD | Background: analogues are also chosen at sample scale, below our 6 km cells (a limitation) |
| A4 | USGS, *Known Terrestrial Analog Sites for Planetary Science* (data release), doi:10.5066/P9J72921 **R** | ~200 sites with coordinates and analogue type | Our validation set (never given to the engine) |
| A5 | NASA (2008), *Analogs fact sheet*; NASA Science, *10 things to know about planetary analogs* **W** | NASA analogue missions run in Antarctica, oceans, deserts, the Arctic and volcanic terrain, chosen by test objective | Background |
| A6 | ESA, *Cataloguing otherworldly landscapes on Earth* (CAFE study) **W ?** | ESA catalogue of analogue sites on all continents | Background: catalogues exist, but none ranks similarity |
| A7 | *Lunar Outpost Analogs*, Springer handbook chapter (2023), doi:10.1007/978-3-030-05323-9_6-2 **W ?** | Reviews analogue use, fidelity and evaluation methods for a lunar outpost | Background: "fidelity" is usually judged qualitatively |
| A8 | Frontiers editorial (2023), *Terrestrial field analogues for planetary exploration*, doi:10.3389/fspas.2023.1323951 **W** | Summarises analogue categories (planetary, process, petrological) | Background |

## B. Classic analogue sites (the ones our engine should, or should not, find)

| # | Source | Site | Use |
|---|---|---|---|
| B1 | Navarro-González et al. (2003), *Science* 302, 1018–1021 **W** | Atacama "Mars-like soils" | Validation site; our engine ranks it 1.2 (best 2%) |
| B2 | Azua-Bustos, González-Silva & Fairén (2022), *Front. Astron. Space Sci.* 8, doi:10.3389/fspas.2021.810426 **W** | Atacama review: driest, oldest desert; ~20 years as a Mars analogue | Discussion: why the Atacama is the top Mars match |
| B3 | Xiao et al. (2017), *Earth-Sci. Rev.* 164, 84–101 **W** | Qaidam Basin: dry, cold, high-UV; dunes, yardangs, playas | Validation; Qaidam ranks 1.7 |
| B4 | Anglés & Li (2017), *JGR Planets* 122, 856–888 **W** | Western Qaidam Basin overview | Same |
| B5 | Meng et al. (2025), arXiv:2501.08584 **F** | Siamese CNN image similarity, Qaidam vs four Mars regions | *Why we didn't* use images: compares appearance, starts from one pre-chosen region |
| B6 | Marchant & Head (2007), *Icarus* 192, 187–222 **W** | Antarctic Dry Valleys microclimate zones as Mars analogue | Validation; the Dry Valleys rank 2.0 |
| B7 | Cabrol et al., High Lakes Project (Licancabur, Andes, 2002–) **W ?** | Altiplano lakes at 4,200–6,000 m: cold, large daily swing, thin air, high UV | Discussion: the Altiplano is our top site for all six Mars zones |
| B8 | USGS (2019), *Walk in the footsteps of the Apollo astronauts*, GSA Field Guide 55, doi:10.1130/2019.0055(12) **W** | Apollo geology training near Flagstaff; Cinder Lake crater fields | Validation; Cinder Lake ranks 3.1, Meteor Crater 3.3 |
| B9 | NASA ARES, BP-1 and JSC-1A lunar simulants **W** | BP-1 is made from the Black Point lava flow; JSC-1A from Merriam Crater ash | Discussion: Black Point ranks 3.5 in our results, and is a NASA lunar-soil simulant source |
| B10 | Eppler et al. (2012), *Acta Astronautica*: Desert RATS 2010 science operations **W** | Rover and EVA tests at Black Point, San Francisco Volcanic Field | Same |
| B11 | PISCES / Mauna Kea ISRU field tests 2010, 2012 (NASA NTRS 20140008708) **W ?** | Oxygen-from-regolith and excavation tests on Mauna Kea | Validation; Mauna Kea ranks 3.8 |
| B12 | Allen et al. (1998), JSC Mars-1 simulant from Pu'u Nene tephra, Hawaii **W ?** | Hawaiian palagonitic tephra as a Mars soil simulant | Discussion: Hawaii appears for both worlds |
| B13 | Haughton-Mars Project, Devon Island (NASA; Lee et al.) **W ?** | Polar-desert impact crater as Mars analogue since 1999 | Validation; Haughton ranks 48 (impact geology, not seen by our variables) |
| B14 | Fernández-Remolar et al. (2005), *EPSL* 240, 149–167 **W** | Río Tinto acid sulphate river as a Meridiani analogue | Validation; ranks 58.9 (mineralogy, not seen; expected miss) |
| B15 | Cousins & Crawford (2011); Cousins et al. (2013) on Askja and Kverkfjöll **W ?** | Iceland volcano–ice interaction as a Mars analogue | Discussion: why Iceland never ranks (process, not climate) |
| B16 | Steele, Amundsen et al., AMASE Svalbard (2006–2011 abstracts) **W** | Bockfjord carbonates as Mars analogue | Validation; Bockfjord ranks 9.9 |

## C. The targets and their environment

| # | Source | What it says | Use |
|---|---|---|---|
| C1 | NASA (2022), 13 Artemis III candidate regions, news release **W** | ~15 × 15 km regions; sunlight, slope, Earth communication | Target definition |
| C2 | NASA (Oct 2024), nine refined regions; LPSC 2026 update (NTRS 20250011660) **W** | Prioritised low-slope area and Earth visibility | Target definition; *why* our targets are extreme ridges |
| C3 | arXiv:2406.19863 (2024), *Evaluating potential landing sites for Artemis III using multi-criteria decision making* **W ?** | GIS + TOPSIS ranking of 1,247 locations by illumination, Earth visibility, PSRs | *Why we didn't* use weighted multi-criteria scoring: it needs subjective weights; ours is a distance with no weights |
| C4 | Mazarico et al. (2011), *Icarus* 211, 1066–1081 **W** | Polar illumination from LOLA over 18.6 years | Background: why Artemis sites sit on sunlit ridges |
| C5 | Paige et al. (2010), *Science* 330, 479–482 **W** | Diviner cold traps near 38 K | Background: polar temperatures far outside Earth's range |
| C6 | Williams et al. (2017), *Icarus* 283, 300–325 **F** | Global Diviner temperatures; 0.5° product | Data source (Moon temperature) |
| C7 | Vasavada et al. (2012), *JGR* 117, E00H18, doi:10.1029/2011JE003987 **W** | Lunar equatorial temperatures and regolith properties from Diviner | Supports the shape of the lunar day curve (why our midpoint overstates the mean) |
| C8 | NASA (2015), First Landing Site / Exploration Zone Workshop, LPI **W** | 47 Exploration Zones, ~100 km radius | Target definition (Mars) |
| C9 | Golombek et al. (2012), *Space Sci. Rev.* 170, 641–737 **W** | MSL landing site selection: latitude, elevation, relief and slope limits | Background: landing sites are picked by engineering and science, not Earth-likeness |
| C10 | Rapp et al. (2006), *Accessible water on Mars and the Moon* **F ?** | Reviews near-surface water on both bodies | Background: water access is a site criterion |

## D. Quantitative similarity: analogue and novelty methods from climate science and ecology

| # | Source | What it says | Use |
|---|---|---|---|
| D1 | Williams, Jackson & Kutzbach (2007), *PNAS* 104, 5738–5742 **W** | Standardised Euclidean distance to map novel and disappearing climates | Lineage of our method |
| D2 | Grenier et al. (2013), *J. Appl. Meteor. Climatol.* 52, 733–752 **W** | Compares six dissimilarity metrics for climate analogues | *Why* the choice of metric matters and must be justified |
| D3 | Mahony et al. (2017), *Global Change Biology* 23, 3934–3955 **F** | Replaces standardised Euclidean distance with a Mahalanobis distance (PCA, truncation of tiny components) | *Why we whiten*: correlated variables otherwise count twice |
| D4 | Fitzpatrick & Dunn (2019), *Nature Comms* 10, 614 **F** | Climate analogues for 540 cities; interactive website | Precedent for one-target-against-all-cells search *and* for a public website |
| D5 | Hamann et al. (2015), *Global Change Biology* 21, 997–1004 **W** | Multivariate climate-analogue search over a whole grid (velocity of climate change) | Precedent for exhaustive nearest-analogue search |
| D6 | Meyer & Pebesma (2021), *Methods Ecol. Evol.* 12, 1620–1633 **F** | Dissimilarity index DI = distance / mean training distance | *Our score is this DI*; we average over target cells instead of using the minimum (explained) |
| D7 | Elith, Kearney & Phillips (2010), *Methods Ecol. Evol.* 1, 330–342 **W** | MESS maps: where predictions extrapolate outside the training range | Parallel to our "earth_reachable_only" flag for variables outside Earth's range |
| D8 | Farber & Kadmon (2003), *Ecol. Modelling* 160, 115–130 **W** | Mahalanobis envelopes outperform box-shaped (BIOCLIM) envelopes | *Why* a multivariate distance and not per-variable thresholds |
| D9 | Etherington (2019), *PeerJ* 7, e6678 **W ?** | Corrects the chi-square interpretation of Mahalanobis distance in ecology | *Why we didn't* turn DI into a chi-square probability: we rank instead |
| D10 | Hargrove & Hoffman (1999/2004), multivariate geographic clustering of ecoregions **W ?** | k-means on many environmental layers to find similar regions | *Why we didn't* cluster: clusters say "same group", not "how alike to this target" |
| D11 | Hargrove, Hoffman & Hessburg (2006), *J. Geogr. Syst.* 8, 187–208 **W** | Mapcurves: comparing categorical maps | Background |

## E. Other attempts at the same problem

| # | Source | What it says | Use |
|---|---|---|---|
| E1 | Sanganeria (2026), *NHSJS* **W** | Ranks candidate Earth sites by image texture against lunar/Mars imagery | Closest prior work; *why we didn't* use texture: not physical, candidate list fixed in advance |
| E2 | NASA Space Apps Challenge 2026: several open tools (e.g. GitHub *terrestrial-analog-finder*, *PROTOTERRA*, *Alpha-deploy*) **W** | Terrain or multi-criteria scores; unvalidated | Shows demand; our contribution is the shared physical scale, the equal-area grid and the validation |

## F. Grid and spatial data structure

| # | Source | What it says | Use |
|---|---|---|---|
| F1 | Górski et al. (2005), *ApJ* 622, 759–771 **R W** | HEALPix: equal-area, hierarchical pixelisation of the sphere | *Why we did*: equal area on all three worlds; nested indexing makes neighbours and windows cheap |
| F2 | Sahr, White & Kimerling (2003), *Cartogr. Geogr. Inf. Sci.* 30, 121–134 **W** | Review of geodesic discrete global grids; lat–lon grids are not equal-area | *Why we didn't* use a latitude–longitude grid |
| F3 | PEAR (2025), *Equal area weather forecasting on the sphere*, arXiv:2505.17720 **W ?** | HEALPix used for global weather models | Precedent: HEALPix in Earth science |

## G. Terrain from elevation models

| # | Source | What it says | Use |
|---|---|---|---|
| G1 | Smith et al. (2010), *GRL* 37, L18204 **W** | LOLA first global data and polar DEMs | Data source (Moon) |
| G2 | Smith et al. (2001), *JGR* 106, 23689–23722 **W** | MOLA global topography, ~1 m vertical accuracy | Data source (Mars) |
| G3 | Fergason, Hare & Laura (2018), HRSC–MOLA blended DEM v2 **R** | 200 m blended Mars DEM | Data source (Mars) |
| G4 | NOAA NCEI (2022), ETOPO 2022 **R ?** | Global relief, surface and bedrock | Data source (Earth); ice thickness = surface − bed |
| G5 | Kreslavsky & Head (2000), *JGR* 105, 26695–26711 **W** | Mars roughness from MOLA at baselines 0.6–20 km | *Why multi-scale roughness*: roughness depends on scale; planetary geomorphology uses several baselines |
| G6 | Rosenburg et al. (2011), *JGR* 116, E02001 **W** | Lunar slope and roughness from LOLA, 17 m–2.7 km; Hurst exponent | Same; also *why we held back* the Hurst/scaling exponent (noisy at our scale) |
| G7 | Grohmann, Smith & Riccomini (2011), *IEEE TGRS* 49, 1200–1213 **W** | Compares six roughness measures across scales | Supports standard-deviation-based roughness |
| G8 | Riley, DeGloria & Elliot (1999), *Intermountain J. Sci.* 5, 23–27 **W** | Terrain ruggedness index | Terrain background |
| G9 | Weiss (2001), ESRI User Conference poster **W** | Topographic position index (TPI) | Definition of TPI |
| G10 | De Reu et al. (2013), *Geomorphology* 186, 39–49 **W** | TPI depends on window size; misleads in heterogeneous terrain | *Why two TPI scales* (7 and 21 km) |
| G11 | Zakšek, Oštir & Kokalj (2011), *Remote Sensing* 3, 398–415 **R ?** | Sky-view factor | Definition of SVF |

## H. Surface temperature

| # | Source | What it says | Use |
|---|---|---|---|
| H1 | Wan (2014), *Remote Sens. Environ.* 140, 36–45 **W** | MODIS Collection-6 LST validation; error SD < 0.5 K at bare-soil sites | Data quality (Earth) |
| H2 | Duan et al. (2019), *Remote Sens. Environ.* **W ?** | Independent C6 validation; daytime RMSE > 2 K at many sites | Honest uncertainty (±2 K) for a future sensitivity test |
| H3 | Good et al. (2017), ATSR LST vs. 2 m air temperature **W ?** | LST and air temperature differ by land cover, elevation, vegetation | *Why we didn't* use air temperature |
| H4 | Nielsen-Englyst et al. (2019), *The Cryosphere* 13, 1005 **W** | Arctic skin vs. 2 m air temperature differences, inversions | Same |
| H5 | Paige et al. (2010); Williams et al. (2017); Vasavada et al. (2012) | see C5–C7 | Moon temperature |
| H6 | Kieffer (2013), *JGR Planets* 118, 451–470 **R** | KRC thermal model for Mars | *Why we did*: the standard model, re-implemented and checked (1.4 K) |
| H7 | Putzig & Mellon (2007), *Icarus* 191, 68–94 **R** | TES apparent thermal inertia | Model input |
| H8 | Mellon et al. (2002), LPSC XXXIII 1416 **F** | First global TES thermal-inertia map | Background to H7 |
| H9 | Christensen et al. (2001), *JGR* 106 **R** | TES experiment (albedo) | Model input |
| H10 | Montabone et al. (2015), *Icarus* 251, 65–95 **R** | Mars dust climatology | Model input |
| H11 | Millour, Forget & Lewis (2012), MCD v5 manual **F** | Mars Climate Database: GCM statistics on a ~5.6° × 3.75° grid | *Why we didn't* rank with it: about 1,000 of our cells per model cell; used only as a check (r = 0.98) |

## I. Rock composition

| # | Source | What it says | Use |
|---|---|---|---|
| I1 | Prettyman et al. (2006), *JGR* 111, E12 **R** | Lunar Prospector GRS element abundances, 2° equal-area | Data source (Moon) |
| I2 | Lucey et al. (2021), *JGR Planets* 126, doi:10.1029/2020JE006777 **W** | Diviner Christiansen-feature mineral maps (1 km) | *Why we didn't*: gives silica anomalies, not SiO₂ and FeO in wt%; later work says CF cannot quantify SiO₂ |
| I3 | Bandfield (2002), *JGR* 107(E6) **R** | TES global mineral maps of Mars | Data source (Mars) |
| I4 | Bandfield, Christensen & Smith (2000), *JGR* **W** | TES factor analysis and end-member recovery | Method behind I3 |
| I5 | Hartmann & Moosdorf (2012), *G³* 13 **R** | GLiM global lithological map | Data source (Earth rock class) |
| I6 | Cox et al. (2023), *Scientific Data* 10 **R** | SCAR GeoMAP of Antarctica | Data source (Antarctic rock) |
| I7 | Gard, Hasterok & Halpin (2019), *ESSD* 11, 1553–1566 **F** | Global whole-rock geochemistry, ~1 million samples | Check of the rock-class → oxide lookup |

## J. Earth's reference land

| # | Source | What it says | Use |
|---|---|---|---|
| J1 | Burton-Johnson et al. (2016), *The Cryosphere* 10, 1665–1677 **W** | Exposed rock is only 0.18% of Antarctica; automated rock/snow separation | *Why* Antarctica needs its own rock-based rule |
| J2 | Fick & Hijmans (2017), WorldClim 2, *Int. J. Climatol.* 37, 4302–4315 **?** | Global climate surfaces | Land mask source |
| J3 | Beck et al. (2023), *Scientific Data* 10, 724 **R** | Köppen–Geiger maps, 1 km | Site description only |

## K. Scaling, whitening and combining variables

| # | Source | What it says | Use |
|---|---|---|---|
| K1 | OECD/JRC (2008), *Handbook on Constructing Composite Indicators* (Nardo et al.) **W** | Standard steps: normalisation, weighting, aggregation, sensitivity | Framework: our steps map onto it; *why we avoid* subjective weights |
| K2 | Dormann et al. (2013), *Ecography* 36, 27–46 **W** | Collinearity distorts models; \|r\| > 0.7 as a warning | *Why we whiten*: the four roughness scales are strongly correlated |
| K3 | Kessy, Lewin & Strimmer (2018), *Am. Stat.* 72, 309–314 **W** | ZCA-cor whitening keeps whitened variables closest to the originals | *Why ZCA and not PCA whitening*: each axis stays interpretable as "its" variable |
| K4 | Mahalanobis (1936), *Proc. Natl. Inst. Sci. India* 2, 49–55 **?** | Generalised distance | Origin of the whitened distance |

## L. Evaluation and statistics

| # | Source | What it says | Use |
|---|---|---|---|
| L1 | Phipson & Smyth (2010), *Stat. Appl. Genet. Mol. Biol.* 9(1), 39 **W** | Exact permutation p = (b+1)/(m+1); never zero | Our validation p-values |
| L2 | Roberts et al. (2017), *Ecography* 40, 913–929 **W** | Random cross-validation fails on spatially structured data; use block CV | *Why we didn't* tune variables on the analogue sites (circularity); how it could be done later |
| L3 | Wilkinson et al. (2016), *Scientific Data* 3, 160018 **W** | FAIR data principles | Data/code availability statement; our manifest and provenance codes |
| L4 | Saltelli et al. (2008), *Global Sensitivity Analysis: The Primer* **?** | Standard text for sensitivity analysis | Future work: Monte Carlo sensitivity test |

## Not cited, and why

| Source in `Literature/` | Reason |
|---|---|
| Zhao & Xu (2011), trajectory similarity by bounding boxes | About moving objects, not places |
| Dorosti et al., trajectory similarity in road networks | Same |
| Luo et al. (2026), *ST-SimDiff*, ICLR | Video understanding with language models; off-topic |
