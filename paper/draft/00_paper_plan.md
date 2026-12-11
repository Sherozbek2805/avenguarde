# Paper plan

Working title: **Where on Earth is most like the Moon's south pole and Mars? A global, multi-variable search for terrestrial analogues of NASA's Artemis III regions and Mars Exploration Zones**

Shorter: *Finding terrestrial analogues for Artemis III candidate regions and Mars Exploration Zones*

## The argument in four sentences

1. Earth analogue sites are mostly chosen by expert judgment, one property at a time, and no published method searches all of Earth's land for the ground most like a given lunar or Martian target.
2. I built a harmonised data cube of Earth, the Moon and Mars on one equal-area grid, plus a search engine that ranks 3.2 million Earth cells by a whitened, multi-variable dissimilarity index.
3. For all 15 NASA targets, Earth's closest ground is high, cold, dry plateau and summit (Altiplano–Atacama, Tibet, Qaidam, Mauna Loa/Kea), yet still 51–105 K too warm for the Artemis regions.
4. Without being told, the engine ranks the analogue sites experts use far above random places: through terrain for the Moon and through temperature for Mars.

## Sections, files and length

| # | Section | Draft | Target length |
|---|---|---|---|
| – | Abstract | write last | 250 words |
| 1 | Introduction and literature review | `01_literature_review.md` | 1.5–2 pages |
| 2 | Data and methods: acquisition, pre-processing, search algorithm, evaluation | `02_methodology.md` | 3–4 pages |
| 3 | Results | `03_results.md` | 3 pages with figures |
| 4 | Discussion | bullet points at the end of `03_results.md` | 1 page |
| 5 | Limitations and future work | same | ½ page |
| 6 | Conclusion | write last | ¼ page |
| – | References | `references.md` | – |
| – | Use of AI statement | end of `02_methodology.md` | short |

**Before writing anything else, check USEF's format rules** (page limit, sections, citation style) and trim to fit.

## What is left out, on purpose

- **The chance test (Monte Carlo p per target)** is not presented. It tests a different question (is the target more Earth-like than its lunar neighbours?), and the Artemis regions fail it *because* NASA chose extreme ridges. The explanation is in `paper/results/SUMMARY.md` §3, for questions.
- **The website** is mentioned in one sentence as an output. The old public address no longer serves it; the code is in `website/`.
- **Off-topic papers** in `Literature/` (two on trajectory similarity, one on video models) are not cited.

## Schedule to 3 January

| Dates | Work |
|---|---|
| 9–12 Dec | Read the drafts; rewrite section 2 in your own words; check every [CHECK] reference |
| 13–16 Dec | Make the six figures (list at the end of `03_results.md`) |
| 17–21 Dec | Rewrite sections 1 and 3; write the discussion from the bullet points |
| 22–24 Dec | Abstract, conclusion; send to the professor |
| 26–30 Dec | Revise from feedback; format to USEF rules |
| 31 Dec–2 Jan | Buffer; final read; submit |

## Questions a judge will ask, and where the answer is

| Question | Answer in |
|---|---|
| Why equal-area cells? | 02 §2.3.1 |
| Why surface temperature, not air temperature? | 02 §2.2 |
| Why whiten, and why within groups? | 02 §2.4.3; 01 §1.4 (Mahony et al.) |
| Isn't temperature doing all the work? | 03 §3.4 (yes for the ranking; terrain still drives the lunar validation) |
| How do you know it works? | 03 §3.3 |
| Why does Iceland never rank? | 03 §3.5 |
| Is the Mars temperature real? | 02 §2.3.4 (modelled; checked against KRC to 1.4 K) |
| What did you do yourself? | Be ready to walk through the pipeline and the decision log (`VARIABLES.md`) |
