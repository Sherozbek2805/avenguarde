# 1. Introduction and literature review

*Draft, 9 December 2026. Rewrite in your own words; the structure and the citations are the point. Every claim below is tied to a source in `references.md`; check the [CHECK] items before submitting.*

## 1.1 Why terrestrial analogues matter

Places on Earth that resemble the Moon or Mars ("terrestrial analogues") support almost every planetary mission. They are used to train crews, test rovers, drills and instruments, calibrate remote-sensing methods, and study processes and life in conditions close to the target (Preston & Dartnell, 2014). The Apollo astronauts learned field geology near Flagstaff, Arizona, at Meteor Crater, on lava flows and in crater fields blasted into the Cinder Lake cinders to copy a part of Mare Tranquillitatis (USGS, 2019). Equipment for extracting oxygen and water from lunar soil was tested on the volcanic slopes of Mauna Kea, Hawaii (PISCES field campaigns, 2010 and 2012). For Mars, the hyperarid core of the Atacama Desert, Chile, has been described as having "Mars-like soils" (Navarro-González et al., 2003). The cold, dry, high Qaidam Basin on the Tibetan Plateau (Xiao et al., 2017; Anglés & Li, 2017) and the McMurdo Dry Valleys of Antarctica (Marchant & Head, 2007) are also standard Mars analogues.

Foucher et al. (2021) argue that no Earth site is a complete analogue. A site is a *functional* analogue: it imitates the target in some properties and not in others, and its use should follow from which properties are imitated. Gravity, air pressure, radiation and day length are never imitated on Earth's surface. The question is therefore never "which place is the Moon?" but "which place is closest in the properties that matter for a given task, and where does the likeness break?"

## 1.2 How analogue sites are chosen today

Most analogue sites were chosen by expert judgment, often for one property at a time: shock geology at impact craters, mineralogy at acid-sulphate springs, preservation of life at evaporites, or logistics (the Cinder Lake field was built near the USGS office in Flagstaff). Preston & Dartnell (2014) reviewed 33 analogue sites for several planetary bodies and noted that the documentation of analogue research is scattered. They called for a global, open-access database of analogues. Catalogues now exist: the USGS *Known Terrestrial Analog Sites* release lists about 200 sites, and the Planetary Terrestrial Analogues Library holds 102 rock samples chosen as possible Martian analogues (Dypvik et al., 2021). These catalogues record *where experts have worked*, not *how alike* a site is to a target.

Few studies ask the question in the other direction: start from a target on the Moon or Mars and search the whole Earth for the closest ground. Meng et al. (2025) trained a Siamese convolutional network to measure image similarity between the Qaidam Basin and four Martian regions. That method starts from one pre-chosen Earth region and compares appearance in images. Sanganeria (2026) ranked candidate Earth sites by two image-texture measures and said clearly that these are not physical elevation or roughness. The 2026 NASA Space Apps Challenge asked for exactly this kind of search, and several teams published tools, but none has been peer-reviewed or validated. To our knowledge, no published method:

1. searches **all** of Earth's land, not a list of candidate sites,
2. compares **physical** quantities (terrain, surface temperature, rock composition) on **one shared scale** for both worlds,
3. uses an **equal-area** grid, so that polar and equatorial ground are treated alike, and
4. **checks the result against the sites experts already use**, without giving those sites to the method.

## 1.3 The targets

NASA's Artemis III mission is planned to land astronauts near the lunar south pole. In August 2022 NASA named 13 candidate landing regions, and in an update (October 2024) it refined these to nine: Peak near Cabeus B, Haworth, Malapert Massif, Mons Mouton Plateau, Mons Mouton, Nobile Rim 1, Nobile Rim 2, de Gerlache Rim 2 and Slater Plain (NASA, 2022; 2024). They were chosen for access to sunlight over the 6.5-day surface stay, line of sight to Earth, landing safety and nearness to permanently shadowed, possibly ice-bearing ground. The south polar region is one of the coldest places in the Solar System: Diviner measurements show cold traps near 38 K (Paige et al., 2010), and the global Diviner dataset documents the Moon's extreme day–night temperature cycle (Williams et al., 2017).

For Mars, NASA's 2015 First Landing Site/Exploration Zone Workshop collected 47 proposals for *Exploration Zones*: areas of about 100 km radius that would hold a landing site, a habitat and regions of scientific and resource interest (NASA, 2015). Access to water, as ground ice or hydrated minerals, was a central criterion (Rapp et al., 2006). We take six such zones as targets: Jezero crater, Gale crater, Gusev crater, Meridiani Planum (Endeavour), Erebus Montes (Arcadia) and Deuteronilus Mensae.

## 1.4 Methods borrowed from climate science and ecology

The problem "find the place most like this one, and say how alike it is" has been studied more in climate science and ecology than in planetary science.

**Climate analogues.** Climate-analogue mapping matches the climate of one place and time with the most similar climate elsewhere (Grenier et al., 2013). Williams et al. (2007) used a standardised Euclidean distance to map where future climates will have no present-day analogue ("novel climates"). Fitzpatrick & Dunn (2019) used the same idea to tell 540 North American cities which present-day place their 2080s climate will resemble. They showed that the approach communicates well to a public audience, through an interactive website.

**Correlated variables.** Mahony et al. (2017) showed two weaknesses of the standardised Euclidean distance. Correlated variables are counted more than once (variance inflation), and the meaning of a distance changes with the number of variables. They replaced it with a Mahalanobis distance computed by rotating onto principal components and rescaling. Directions with negligible variance are truncated so they are not blown up. Whitening, the general operation of turning correlated variables into uncorrelated ones of unit variance, has many equivalent forms. The symmetric ("ZCA") form keeps the whitened variables closest to the original ones (Kessy et al., 2018).

**Dissimilarity index.** Meyer & Pebesma (2021) defined a *dissimilarity index* (DI) to judge where a spatial prediction model can be trusted. The DI is the distance of a new location to the training data in standardised predictor space, divided by the mean pairwise distance within the training data. Dividing by this typical distance makes the index unitless and comparable between models.

**Significance by simulation.** When a null distribution has no closed form, it can be simulated. With B random draws, an exact p-value is (1 + number of draws at least as extreme) / (1 + B), which is never zero (Phipson & Smyth, 2010).

## 1.5 The gap, and this study

Analogue selection is mostly expert-driven and property-by-property. The few quantitative attempts compare images, start from pre-chosen Earth regions, or have not been validated. Climate and ecological science, meanwhile, has developed sound tools for exactly this kind of search: shared scales, whitened distances, a unitless dissimilarity index and simulated nulls.

This study brings those tools to planetary analogues. Its research questions are:

- **RQ1.** For each Artemis III candidate region and each Mars Exploration Zone, which ice-free land on Earth is most alike, across terrain, surface temperature and rock composition, and where does the likeness break?
- **RQ2.** Without being told where they are, does the method rank the analogue sites that experts already use above random places on Earth?
- **RQ3.** Which group of variables drives the ranking?

The contributions are:
1. A harmonised data cube of Earth, the Moon and Mars on one equal-area grid, about 6–7 km per cell. It holds 131 layers built from 17 public datasets (NASA, ESA, NOAA, USGS and academic compilations), and every layer carries its source, coverage and quality checks.
2. A search engine that ranks every one of 3.2 million Earth cells against any lunar or Martian target and describes each result site variable by variable, in physical units.
3. An independent validation against published analogue sites, and an ablation that shows which variables drive the result.

---

### Notes for you (delete before submission)

- **Length:** this is about 1,300 words. A fair paper usually gives the introduction and literature review 1.5–2 pages. Cut section 1.4 first if space is short, but keep the Meyer & Pebesma and Mahony paragraphs: they justify your method.
- **Say it in your voice.** Judges will ask, "Why did you use a Mahalanobis distance?" The answer is in 1.4: correlated roughness scales would otherwise be counted four times (Mahony et al., 2017).
- **More reading, if you have time:** the full text of Foucher et al. (2021) (open access on HAL, hal-03130725) and Xiao et al. (2017). Both are central and you have only their abstracts so far.
