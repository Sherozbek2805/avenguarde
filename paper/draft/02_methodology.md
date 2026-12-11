# 2. Materials and methods

*Draft v2, 11 December 2026. Every number comes from the repository (`README.md`, `CUBE_STATE.md`, the method specification rev11, the `build/` scripts, `cube/cube_manifest.json`, `paper/results/`). Each step says what was done, **why**, and **why not** the obvious alternative, with sources. The sources are listed in `literature_catalogue.md`. Rewrite in your own words, and keep the numbers.*

## 2.1 Conceptual framework

A terrestrial analogue is never a copy of a place on another world. It matches some properties and not others (Preston & Dartnell, 2014; Foucher et al., 2021). This study therefore treats "how alike?" as a **multivariate distance** between environments. The same idea is used to find climate analogues and novel climates on Earth (Williams et al., 2007; Hamann et al., 2015; Mahony et al., 2017; Fitzpatrick & Dunn, 2019). Two consequences follow:

1. The properties must be measured the **same way** on all three worlds: the same physical quantity, in the same unit, on cells of the same size.
2. The answer must say **which** properties agree and which do not, not only a single score.

The method has four stages (Figure 1): data acquisition, pre-processing into one data cube, the search, and evaluation against known analogue sites.

> **Figure 1.** Overview of the method. (1) Elevation, surface temperature and rock composition for Earth, the Moon and Mars, from public missions and maps. (2) All layers are placed on one equal-area HEALPix grid. Earth's reference land is ice-free, water-free land, with exposed rock in Antarctica. The same terrain, thermal and composition variables are derived on every world. (3) For a target region, every Earth cell is scored: a shared physical scale, whitening within each variable group, and a dissimilarity index (DI). The cells are ranked, the best 1% are grouped into sites, and each site is described variable by variable. The two example maps show the rank of every Earth cell for Haworth (Moon) and Jezero crater (Mars). (4) The results are checked against analogue sites that experts already use, and by removing one variable group at a time. *File: `paper/figures/fig1_methodology.png` (300 dpi), `.pdf` (vector). Script: `paper/figures/fig1_methodology.py`.*

## 2.2 Study areas and targets

**Targets.** Fifteen targets are built in.
- **Nine NASA Artemis III candidate regions** near the lunar south pole, using the October 2024 polygons (NASA, 2024), which refined the 13 regions of 2022 (NASA, 2022). They are small: 5 to 90 cells.
- **Six Mars Exploration Zones** from the 2015 Human Landing Sites workshop (NASA, 2015). Each is a disc of 100 km radius around the zone centre, about 680 cells.

A cell belongs to a target when its centre lies inside the outline. Users can also draw their own target on the website.

*Why these targets.* They are the places where people are actually planned to land. NASA chose the Artemis regions for sunlight, gentle slopes and a view of Earth for communication (Mazarico et al., 2011; NASA, 2024). Earth-likeness played no part, and that is why they sit on sunlit ridges and crater rims, the most extreme ground near the pole. Mars landing sites are likewise chosen by engineering limits and science goals (Golombek et al., 2012). So it is a real, open question which places on Earth resemble them.

*Why not a multi-criteria site score.* Landing-site studies rank places with weighted criteria (e.g. a TOPSIS ranking of Artemis III sites, arXiv:2406.19863). That needs subjective weights for each criterion. Our question is different: it is *similarity*, not suitability. A distance needs no weights (OECD/JRC, 2008, discuss how weighting choices change composite rankings).

**Search area on Earth.** All of Earth's ice-free, water-free land (Section 2.4.2).

## 2.3 Data acquisition

All data are public (Table 1). The raw downloads total about 30 GB, plus about 30 GB of full-resolution elevation grids. Each derived layer records its source in a manifest (`cube/cube_manifest.json`), in the spirit of the FAIR principles (Wilkinson et al., 2016).

**Table 1. Input data.**

| World | Dataset | Resolution | Used for |
|---|---|---|---|
| Moon | LRO LOLA global elevation, LDEM 118 m (Smith et al., 2010) | 118 m | terrain |
| Moon | LRO Diviner Global Cumulative Products (Williams et al., 2017) | 0.5°, 96 local-time bins | surface temperature |
| Moon | Lunar Prospector GRS element abundances (Prettyman et al., 2006) | 2° equal-area (~61 km) | SiO₂, FeO |
| Mars | MOLA–HRSC blended elevation v2 (Fergason et al., 2018; MOLA: Smith et al., 2001) | 200 m | terrain |
| Mars | TES thermal inertia (Putzig & Mellon, 2007) and albedo (Christensen et al., 2001); dust climatology (Montabone et al., 2015) | 3–7 km | inputs to the temperature model |
| Mars | TES mineral maps (Bandfield, 2002) | 4 px/deg (~15 km) | SiO₂, FeO |
| Earth | ETOPO 2022, 15 arc-second, surface and bedrock (NOAA NCEI, 2022) | ~460 m | terrain; ice thickness |
| Earth | MODIS land surface temperature MOD11C3 + MYD11C3 v061, year 2025 (Wan, 2014) | 0.05°, monthly | surface temperature |
| Earth | GLiM (Hartmann & Moosdorf, 2012); SCAR GeoMAP for Antarctica (Cox et al., 2023); checked against Gard et al. (2019) | polygons | rock class → SiO₂, FeO |
| Earth | WorldClim 2.1 valid-data footprint (Fick & Hijmans, 2017) | 30 arc-second | land mask |
| Earth | Köppen–Geiger (Beck et al., 2023); USGS Known Terrestrial Analog Sites | – | site description and validation only; never ranked |

**Why these three groups of variables.** Terrain, surface temperature and rock composition are the properties that define an analogue for the *field work* the targets need: walking and driving (terrain), equipment and operations (temperature), and geology and samples (composition). Lunar simulants and training sites were picked on the same three grounds. BP-1 simulant comes from the Black Point lava flow, which was also a NASA rover test site (Eppler et al., 2012), and Apollo crews trained at Cinder Lake and Meteor Crater (USGS, 2019). These are also the only three properties with global maps on all three worlds.

**What was left out, and why.**
- *Atmosphere, radiation, gravity.* No place on Earth differs in these, so they cannot rank Earth cells. They are named as limits in every site description instead.
- *Detailed mineralogy and water (ice, sulphates, clays).* These make some famous analogues, such as Río Tinto (Fernández-Remolar et al., 2005) and the Svalbard carbonates (AMASE). But the target-side maps are coarse or patchy, and on Earth they are point samples. This limitation is tested in the validation (Section 2.6).
- *Images and texture.* Image similarity (Meng et al., 2025; Sanganeria, 2026) compares appearance, which depends on lighting and sensor. It also starts from a short list of candidate places chosen beforehand. Physical variables can be compared in their own units and searched over all of Earth.

**Two sources were tried and replaced.**
- *WorldClim air temperature → MODIS surface temperature.* WorldClim reports air temperature 2 m above ground. The Moon has no air, and Diviner measures the surface itself. Surface and air temperature differ systematically, by several kelvin and in opposite directions by day and by night, depending on land cover, elevation and snow (Good et al., 2017; Nielsen-Englyst et al., 2019). Comparing lunar surface with Earth air would compare two different quantities. MODIS surface temperature has errors below about 0.5 K at bare-soil validation sites (Wan, 2014), and up to about 2 K by day at some sites (Duan et al., 2019).
- *Mars Climate Database → a surface heat-balance model.* The MCD (Millour et al., 2012) is a global climate model on a 5.625° × 3.75° grid, about 355 × 227 km. That is 3,072 values for all of Mars, or about 1,024 of our cells per value. Its "high-resolution" mode changed none of the 3,072 values (difference 0.000000 K), and point-by-point access would have needed about 9.3 million requests. It is kept only as a check (Section 2.4.4).

## 2.4 Pre-processing

### 2.4.1 One equal-area grid for three worlds

Each world is divided with HEALPix (Górski et al., 2005) in nested order (Table 2). Resolutions were chosen so that a cell is about 6–7 km across on all three worlds.

**Table 2. The grid.**

| World | Nside | Cells | Cell side |
|---|---|---|---|
| Earth | 1024 | 12,582,912 | 6.37 km |
| Moon | 256 | 786,432 | 6.95 km |
| Mars | 512 | 3,145,728 | 6.79 km |

*Why equal area.* Every cell must count the same in a rank ("the best 1% of Earth's land"), and the Artemis targets lie within a few degrees of the pole. On a latitude–longitude grid, cell area shrinks toward the poles, so polar ground would be over-counted and polar windows distorted (Sahr et al., 2003). HEALPix cells have exactly equal area. Its nested numbering makes neighbours and coarser levels cheap to find. It is also used for global Earth-system grids, not only in astronomy (e.g. equal-area weather models; PEAR, 2025).

*Why not another global grid.* Geodesic grids (hexagons, triangles; Sahr et al., 2003) are also equal-area. HEALPix was chosen because one well-tested library (astropy-healpix) serves all three worlds with the same code.

*Why 6–7 km.* This is the finest size the coarsest *important* inputs support. Diviner is 0.5° (about 15 km at the equator), MODIS is 0.05° (about 5.5 km), and the TES maps are about 15 km. A finer grid would only copy the same value into more cells. A coarser one would blur the small Artemis regions to a single cell.

**Aggregation.** Each variable is first computed on a working grid of about 460 m. Each HEALPix cell then takes the **area-weighted mean** of the working-grid values inside it. Where a source is coarser than a cell (Lunar Prospector, TES), the cell copies the value of the source cell it lies in. Each cell of each layer carries a provenance code: binned, copied from coarser, absent, or no valid source. *Why:* a copied value is not an independent measurement, and blocks of identical values can mislead statistics, so they are flagged.

### 2.4.2 Earth's reference land

The search compares the target with **ice-free, water-free land**, because field analogue work is not done on ice sheets or lakes.
- **Ice:** ETOPO 2022 surface elevation minus bedrock elevation gives the ice thickness.
- **Water:** the water class of GLiM.
- **Antarctica (south of 60°S):** the ice-thickness rule failed in both directions. It admitted 3,155 cells whose median exposed-rock share is about 8%, and it left out 105 cells that are more than half rock, including the Vestfold Hills. Here membership uses the share of exposed rock and moraine in SCAR GeoMAP (Cox et al., 2023), where the rock share is greater than 0.5.

*Why a special rule for Antarctica.* Exposed rock is only about 0.18% of Antarctica (Burton-Johnson et al., 2016), so a few kilometres of error in an ice-thickness grid decides whether a nunatak counts as land. The Dry Valleys and the Vestfold Hills are classic Mars analogues (Marchant & Head, 2007), so getting them right matters.

A cell is in the reference population when more than half of it is reference land and every variable is present. That gives **3,245,417 Earth cells**. Every rank in this paper is a rank within this population.

### 2.4.3 Terrain

Eight variables describe the ground at several scales (Table 3). Window statistics use summed-area tables, and the east–west window width is scaled by 1/cos(latitude) so that windows are square on the ground.

**Table 3. Terrain variables.**

| Variable | Definition | Scale |
|---|---|---|
| `slope` | elevation gradient across a centre-to-centre baseline | 7 km (7.58 km achieved) |
| `roughness_5.25km`, `_10.5km`, `_21km`, `_42km` | standard deviation of elevation in a square window | four window sizes |
| `tpi_7km`, `tpi_21km` | topographic position index: elevation minus the window mean (Weiss, 2001) | 7 and 21 km |
| `svf_30km` | sky-view factor: share of sky not hidden by terrain, 16 directions to 30 km (Zakšek et al., 2011) | 30 km |

*Why several scales.* Roughness depends on the scale at which it is measured. A surface can be smooth at 1 km and rugged at 20 km. Planetary studies therefore measure it at a series of baselines. Kreslavsky & Head (2000) used 0.6–20 km on Mars; Rosenburg et al. (2011) used 17 m–2.7 km on the Moon. Our four windows double in size from 5 to 42 km, from cell scale to landscape scale. Grohmann et al. (2011) compared roughness measures across scales and found that standard-deviation-based measures work well and are easy to interpret.

*Why two TPI scales.* The TPI of a place changes with window size: a hill on a valley floor is "high" in a small window and "low" in a large one (De Reu et al., 2013). Two windows (7 and 21 km) capture both.

*Why the sky-view factor.* It records how enclosed a place is (crater floor or open plain), which matters for horizons, light and communication at the lunar pole (Mazarico et al., 2011). Above 80° latitude, a horizon search along a latitude row follows a curved path, so the SVF is computed on a polar stereographic projection there.

*Why not the roughness scaling (Hurst) exponent.* It describes how roughness grows with scale, and it differs between lunar highlands and maria (Rosenburg et al., 2011). It was built and then held back. At our cell size its signal was only 2.1 times its estimation noise, and 21.8% of cells had values above 1, which means single features and not texture.

### 2.4.4 Surface temperature

All three worlds use **surface** temperature in kelvin, summarised by up to three variables:
- `temp_level`: the level about which the temperature swings;
- `temp_range_diurnal`: the day–night swing;
- `temp_range_seasonal`: the swing over the year (Earth and Mars only; the Moon's axial tilt is 1.5°).

*Why these three and not a monthly series.* The three summaries mean the same thing on all three worlds, even though a "day" is 24 hours on Earth, about 29.5 Earth days on the Moon and 24.6 hours on Mars.

**Earth.** MODIS from Terra (about 10:30 and 22:30 local time) and Aqua (about 13:30 and 01:30), for the twelve months of 2025. For each month, the level is the mean of the available times and the swing is the maximum minus the minimum. `temp_level` and `temp_range_diurnal` are means over months. `temp_range_seasonal` is the maximum minus the minimum of the monthly levels. At least 6 valid months are required. Four fixed times miss the true daily extremes, so Earth's day–night swing is a **lower bound**.

*Why one calendar year.* Using the same year for both satellites gives the four local times one time span. One year is a limitation (Section 4).

**Moon.** Diviner gives bolometric temperature in 96 local-time bins (Williams et al., 2017). Per cell, the day maximum and night minimum are taken: `temp_range_diurnal` = maximum − minimum, `temp_level` = their midpoint. The lunar day has a long cold night and a sharp noon peak (Vasavada et al., 2012), so the midpoint lies *above* the true time average. Every Moon–Earth temperature gap reported here is therefore an **underestimate**: the true gap is larger.

**Mars.** No measured map of Mars surface temperature exists at 7 km. The temperature is therefore **modelled** with a one-dimensional heat-balance model: a NumPy re-implementation of the one-point mode of KRC (Kieffer, 2013), the standard thermal model used for Mars landing-site studies. Its inputs are TES thermal inertia (Putzig & Mellon, 2007; Mellon et al., 2002), albedo (Christensen et al., 2001), surface pressure from elevation, latitude, and dust opacity (Montabone et al., 2015). It reproduces KRC's own reference cases to a median of 1.4 K. It was run into a lookup table over 12 seasons (Ls) × 12 local times, and each cell is read by interpolation.

*Check against the MCD.* At the MCD's coarse scale, the modelled values agree with it: r = 0.976 for the level (median |difference| 4.58 K), 0.982 for the day–night swing (5.23 K) and 0.978 for the seasonal swing (4.94 K). **Mars temperatures in this study are modelled, not measured**, and the paper says so wherever they appear.

### 2.4.5 Rock composition

Silica (SiO₂) and total iron (FeO), in weight percent.
- **Moon.** Lunar Prospector GRS (Prettyman et al., 2006), 2° equal-area cells of about 61 km, copied to our cells. *Why not the Diviner silica map* (Lucey et al., 2021, 1 km)? It measures a Christiansen-feature position, which tracks silica but cannot be turned into SiO₂ weight percent [CHECK: 2024 JGR Planets paper, doi:10.1029/2024JE008814], and it gives no FeO. GRS gives both oxides, in weight percent, from one instrument with published errors.
- **Earth.** No global map of measured rock chemistry exists. Each cell's rock class comes from GLiM (Hartmann & Moosdorf, 2012), or GeoMAP in Antarctica, and is converted to typical oxide contents with a lookup table. The table was checked against about one million whole-rock analyses (Gard et al., 2019).
- **Mars.** TES mineral abundances (Bandfield, 2002; method: Bandfield et al., 2000) are converted to oxides by the stoichiometry of each mineral group. TES deconvolution works only on warm, dust-free surfaces, so many cells have no composition. Mars targets are therefore run twice: without composition on the full target (the main result), and with composition on the cells that have it.

*Why keep a weak group.* Composition is the weakest group at both ends. On Earth it is one value per rock class. On the Moon, a 15-cell target spans only a few GRS values. It is kept because geology is half of what an analogue is used for, and the ablation (Section 2.6) measures how much it actually changes the ranking.

### 2.4.6 Quality control

1. **Gates written before each build.** The plausible range of every layer was written down before the layer was built. Each layer was then checked for range, coverage, support and (for copied layers) the number of distinct values. *Why coverage as well as range:* an early Mars elevation grid passed its range check while 99.7% of it was empty.
2. **A validator** (`build/cube_validate.py`) checks the whole cube (131 layers) against its manifest: files, shapes, provenance codes and variable counts. It passes with zero failures.
3. **A decision log.** Every method decision is dated and explained in `VARIABLES.md` (B1–B40), including decisions that were later reversed.

## 2.5 The search algorithm

### 2.5.1 Step 1: one shared scale

For each variable and pair (Earth–Moon, Earth–Mars),
$$z = \frac{x-\min}{\max-\min},$$
with the minimum and maximum over Earth's reference cells and the target world together. Then z = 0.30 is the same physical value on both worlds.

*Why.* The site descriptions must show gaps that mean the same thing on both worlds. This is the normalisation step of a composite indicator (OECD/JRC, 2008). It is a linear map, so it changes no distance in step 2.

### 2.5.2 Step 2: standardise, then whiten within groups

1. Standardise by Earth's mean and standard deviation: $u=(z-\mu_E)/\sigma_E$.
2. Within each group g (terrain, thermal, composition): $v_g = u_g W_g$, with $W_g = R_g^{-1/2}$, where $R_g$ is the correlation matrix of the group over Earth's reference cells. Eigenvalues below 0.10 are raised to 0.10.
3. The distance between cells a and b is $d(a,b)=\sqrt{\sum_g \lVert v_g(a)-v_g(b)\rVert^2}$.

*Why standardise by Earth.* Earth is the population being ranked, so a unit means "one typical Earth difference" in every variable.

*Why whiten.* The four roughness scales are strongly correlated. In a plain Euclidean distance, roughness would count about four times and the thermal group about once. Correlated predictors distort results this way across environmental science (Dormann et al., 2013). Mahony et al. (2017) showed that climate-analogue distances should account for correlation (a Mahalanobis distance), and that tiny, noisy components must be held down, which is what the 0.10 eigenvalue floor does. Multivariate (Mahalanobis) envelopes also describe environmental niches better than one threshold per variable (Farber & Kadmon, 2003).

*Why ZCA-cor and not PCA whitening.* Both decorrelate. ZCA-cor whitening keeps each new axis as close as possible to its original variable (Kessy et al., 2018), so "roughness at 21 km" still means roughness at 21 km after whitening. PCA axes mix variables and cannot be named.

*Why within groups and not across all variables.* A joint whitening would mix temperature into terrain axes, and then "which group is this difference in?" would have no answer. The site descriptions and the ablation both need that answer. With block-diagonal whitening a group can be removed by dropping its columns, with nothing re-fitted.

*Why not turn the distance into a probability.* A Mahalanobis distance can be read against a chi-square distribution, but only under assumptions (normal variables) that these terrain and temperature data do not meet (Etherington, 2019). Ranks need no such assumption.

### 2.5.3 Step 3: dissimilarity index and rank

$$\mathrm{DI}(e)=\frac{1}{\bar d}\cdot\frac{1}{|T|}\sum_{t\in T} d(e,t),$$

where $\bar d$ is the mean distance between Earth reference cells (3.7247 for Earth–Moon, 12 variables; 3.9898 for Earth–Mars, 13; 3.4586 for Earth–Mars without composition). DI = 1 means "as different as two typical Earth places". Each Earth cell's **rank** is the share of reference cells with a smaller DI.

*Why this index.* Dividing by $\bar d$ makes the score unit-free and comparable across targets. This is the dissimilarity index of Meyer & Pebesma (2021), developed to show where a model is asked about conditions unlike anything it knows. *Why the mean and not the minimum over target cells:* Meyer & Pebesma use the nearest training point. Here, an Earth cell that matches only one corner of a 680-cell zone is not an analogue of the zone, so the distance is averaged over all target cells (duplicates removed).

*Why rank and not a threshold on DI.* The values of DI depend on the target. A share of Earth ("best 1%") means the same thing for every target, and ranking every cell against a reference set follows climate-analogue practice (Hamann et al., 2015; Fitzpatrick & Dunn, 2019).

*Why not clustering.* Clustering into ecoregions (Hargrove & Hoffman, 2004) says which group a place belongs to, not how close it is to one particular target.

### 2.5.4 Two ranking systems

The Artemis regions are 51–105 K colder than any ice-free ground on Earth, and their day–night swing is 117–166 K larger (Section 3). For such variables no Earth cell can come close. Two systems are therefore run:
- **all_variables** (main result): every variable counts.
- **earth_reachable_only**: a variable is left out when the target's median lies outside Earth's entire range. It is then reported as one of Earth's limits.

*Why both.* This is the same problem as extrapolation in species-distribution models, where MESS maps show where a target lies outside the reference range (Elith et al., 2010). Reporting both makes it clear how much of the ranking comes from conditions Earth cannot reach.

### 2.5.5 Step 4: sites and their description

Cells in the best 1% that touch (eight neighbours) form a **site**. Up to 20 sites are reported per target. Each site gets:
- for every variable, Earth's value, the target's value and the gap on the shared scale, marked *agrees* (< 0.10), *partial*, or *differs* (> 0.25);
- the group distances, and the worst group;
- plain sentences from a fixed table: what the site can stand in for, what it cannot, and what no place on Earth offers;
- context that never enters the ranking: Köppen class (Beck et al., 2023), rock class, and the nearest USGS analogue site within 100 km. A site with none nearby is a "new candidate".

*Why per-variable verdicts.* Every analogue is partial (Foucher et al., 2021). A user needs to know *which* part matches.

## 2.6 Evaluation

The analogue catalogues are **never** given to the engine. They are used only afterwards (`paper/analyses.py`).

**Validation: does the engine find the places experts already use?** Three site lists were fixed before any result was seen:
1. nine lunar analogue sites (Apollo training sites, PISCES and later lunar test sites);
2. the 34 Mars-tagged sites of the USGS catalogue;
3. the 10 of those whose description names a climate or terrain setting (desert, arid, polar, permafrost, glaciation, periglacial, playa), which are the properties our variables can see.

A fourth list of 177 impact craters is a contrast. Most are smaller than one 6–7 km cell, so the engine *should not* find them.

Each site's score is the median rank of Earth cells within 25 km (100 km for regional sites). It is taken as a median over the targets of a world and then averaged over the list; chance is 50. Each list is compared with 10,000 random lists of the same size under two nulls: random land, and random land at the same latitude (±5°). p = (1 + number of random lists as good) / (1 + 10,000) (Phipson & Smyth, 2010).

*Why two nulls.* Many known analogues lie in cold, dry, high places. The latitude-matched null removes the advantage a site gets just from its latitude band, so it is the strict test.

*Why the site lists were never used for tuning.* Choosing variables or weights to fit the known sites and then testing on the same sites would be circular. In spatial data even held-out sites nearby are not independent (Roberts et al., 2017). The engine's settings were fixed on 14 November 2026, before this evaluation.

**Ablation: which variables drive the ranking?** Each target is re-ranked without each group and with each group alone (six variants). Each variant is compared with the full model by the overlap of the best 1% (Jaccard index) and by the validation score.

## 2.7 Summary of design choices

**Table 4. What was done, what was not, and why.**

| Step | Choice | Alternative not taken | Reason | Sources |
|---|---|---|---|---|
| Similarity | Multivariate distance over physical variables | Image or texture similarity | Appearance depends on light and sensor; needs a pre-chosen candidate list | Meng 2025; Sanganeria 2026; Williams 2007 |
| Similarity | Distance (no weights) | Weighted multi-criteria score | Weights are subjective; the question is similarity, not suitability | OECD/JRC 2008; arXiv:2406.19863 |
| Grid | HEALPix, equal area, 6–7 km | Latitude–longitude grid | Unequal areas over-count polar ground, where the targets are | Górski 2005; Sahr 2003 |
| Earth land | Ice-free, water-free; GeoMAP rock in Antarctica | Ice thickness everywhere | Rock is 0.18% of Antarctica; the rule failed in both directions | Burton-Johnson 2016; Cox 2023 |
| Terrain | Roughness at 4 scales, TPI at 2, SVF | One scale; Hurst exponent | Roughness and TPI depend on scale; the Hurst exponent was too noisy at 7 km | Kreslavsky & Head 2000; Rosenburg 2011; De Reu 2013 |
| Temperature | Surface temperature (MODIS) | Air temperature (WorldClim) | The Moon has no air; surface and air temperatures differ systematically | Good 2017; Nielsen-Englyst 2019; Wan 2014 |
| Mars temperature | 1-D heat-balance model (KRC) | Mars Climate Database | MCD: ~1,024 of our cells per value; used as a check (r ≈ 0.98) | Kieffer 2013; Millour 2012 |
| Moon composition | Lunar Prospector GRS | Diviner CF silica map | GRS gives SiO₂ and FeO in wt%; the CF map does not | Prettyman 2006; Lucey 2021 |
| Correlation | Whitening (ZCA-cor) within groups | Plain Euclidean; PCA; joint whitening | Avoids double-counting; keeps axes named; keeps groups separable | Mahony 2017; Dormann 2013; Kessy 2018 |
| Score | DI, mean over target cells | Nearest target cell; chi-square probability | Must resemble the whole target; normality not met | Meyer & Pebesma 2021; Etherington 2019 |
| Out-of-range | Report both systems | Silently drop variables | Shows what Earth cannot reproduce | Elith 2010 |
| Evaluation | Fixed site lists, two nulls, no tuning | Tune variables to the known sites | Circular; spatial dependence | Roberts 2017; Phipson & Smyth 2010 |

## 2.8 Implementation and reproducibility

Python with NumPy, SciPy and astropy-healpix; the engine is about 700 lines. All random draws use fixed seeds. Automated tests: engine specification 46 of 47 (the one difference, 0.9% between two random subsamples, is documented), custom targets 14 of 14, Mars custom targets 5 of 5, web API 15 of 15. One target takes a few seconds (Moon) to about 10 minutes (Mars, 680 cells) on a laptop. Code, cube, results and website are in the public repository.

**Use of generative AI.** An AI assistant (Claude, Anthropic) was used to write code and draft text under the author's direction. Every method decision was made by the author and is dated in the decision log. *(Check USEF's required wording.)*

---

### Notes for you (delete before submission)

- **Renumber the results tables.** Table 4 is now the design-choices table, so tables 4–9 in `03_results.md` become 5–10.
- **Length.** This is about 3,600 words. If you must cut, keep 2.1, 2.4.1, 2.4.2, 2.5 and Table 4. Move Tables 1 and 3 and section 2.4.6 to an appendix. Table 4 alone answers most "why did you…" questions from judges.
- **[CHECK] items:** the 2024 JGR Planets paper on the Christiansen feature. Open it and confirm the authors and wording before citing.
- **The chance test stays out**, as you decided.
