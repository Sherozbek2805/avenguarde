# Mars Exploration Zone check: 2015 workshop abstracts vs. our EZ list

STATUS: COMPLETE (30 Dec 2026). No file in the project folder was changed.

Our list: `D:\NASA hacathon\build\targets_mars_csv.py`, list `EZ`, 43 entries from 41 abstracts.
Sources read: the saved session listings (sess102, 151, 201, 251, 301, 302, 351, 501), program, agenda, meeting page, author index, and the text of all 51 abstracts (reading-order text in the `raw` folder; two-column text in `txt`). Every abstract had readable text; none was a scanned image. Figures were looked at for 1006, 1009, 1023, 1030, 1032, 1040, 1044, 1051.

Conversions used: E = 360 - W; decimal = deg + min/60 + sec/3600; 1 degree on Mars = 59.2 km (radius 3389.5 km).

## Short answer

- All 43 entries in our list agree with the words of the abstract. No west/east mix-up, no wrong latitude sign, no conversion error (largest rounding difference 0.03 km).
- Three entries need a note, because the coordinate is not the zone centre or the abstract contradicts itself: 1032 Huygens (crater centre, the two proposed landing sites are roughly 90-120 km away), 1021 West Noachis (landing site, the zone centre is 13.6 km away), 1054 Eastern Valles Marineris (landing site matches, the stated zone limits point to a centre about 30 km south).
- Four oral-program proposals are missing from our list: 1030 Cohen (SW Meridiani Planum), 1040 Montano (Gale crater), 1044 Plaut (Deuteronilus Mensae), 1051 Gupta (Hypanis). None of the four writes a centre in its text. One poster (1049, Holden crater) names a site from a GIS method and gives no coordinates.
- The saved program and meeting pages give no total number. Counting from the program: 51 abstracts, 45 oral talks, and those 45 talks contain 47 zones (two talks propose two zones each). Our 43 + the 4 missing = 47.

## (a) One row per abstract

"Ours" = lat N, lon E in our list. Verdict words: match / differs / not in our list / no centre given / no zone.

| # | First author | Zone name | Coordinate as written in the abstract | Decimal lat N, lon E | Ours | Verdict |
|---|---|---|---|---|---|---|
| 1002 | Barker | Phlegra Dorsa, Arcadia Planitia | "a Landing Site (LS) located in Arcadia Planetia, along the Phlegra Dorsa, at 39°N 172°E" | 39.0, 172.0 | 39.0, 172.0 | match |
| 1005 | Boatwright | Southern Nectaris Fossae | "within 100 km radius of a landing site located at approximately 28.88°S 300.29°E" | -28.88, 300.29 | -28.88, 300.29 | match |
| 1006 | Kochemasov | Valles Marineris mouth, south Acidalia | "Proposed EZ in the southern Acidalia Planitia has coordinates: 40°W and 20°N" (text layer garbled, read from the page image) | 20.0, 320.0 | 20.0, 320.0 | match |
| 1007 | McEwen | Eastern Melas Chasma | "This region (see figure; center ~11.7 S, 290.0 E)" | -11.7, 290.0 | -11.7, 290.0 | match |
| 1008 | Longo | Gusev crater | "The crater is located ... at 14.5° S, 175.4° E" (crater, not zone centre; ellipse is "2.5 kilometers" from the Columbia Hills; EZ "200 kilometers in diameter and covers all parts of the impact basin") | -14.5, 175.4 | -14.5, 175.4 | match (crater coordinate; no separate centre in text, as our list already says) |
| 1009 | Horgan | Mawrth Vallis | "The plateau above the Mawrth Vallis outflow channel near 340.8°E, 24.3°N" | 24.3, 340.8 | 24.3, 340.8 | match (plateau coordinate; see note 4) |
| 1010 | Markle | Nili Fossae | "The landing site, located approximately at 22.05°N, 76.95°E" | 22.05, 76.95 | 22.05, 76.95 | match |
| 1011 | Viola | Erebus Montes | "This proposed site is centered near 192.1°E, 39.0°N" | 39.0, 192.1 | 39.0, 192.1 | match |
| 1011 | Viola | Acheron Fossae | "This proposed site is centered near 220.6°E, 39.8°N" | 39.8, 220.6 | 39.8, 220.6 | match |
| 1012 | Davila | Hebrus Valles | "(Fig 1, centered at 20°05' N, 126°38' E)" | 20.0833, 126.6333 | 20.083, 126.633 | match |
| 1015 | Laine | Newton crater | "Latitude and longitude of the proposed EZ: 40.6° S / 200° E" | -40.6, 200.0 | -40.6, 200.0 | match |
| 1016 | Yakovlev | Zephyria Planum hills | "landing point coordinates 1°22,3'S; 157°8,5'E" | -1.3717, 157.1417 | -1.372, 157.142 | match |
| 1017 | Wright | Cerberus | "200 km diameter Exploration Zone with center landing site at 10° N, 162° E" (Figure 2 caption) | 10.0, 162.0 | 10.0, 162.0 | match |
| 1018 | Stoker | Mid-latitude ice (Amazonis Planitia region) | "Specific Landing Site proposed: 46.16N, 188.8 E" | 46.16, 188.8 | 46.16, 188.8 | match |
| 1019 | Farrell | Chryse Planitia, Viking 1 site | "The proposed EZ, centered at latitude 22.3°N and longitude 48.3°W" | 22.3, 311.7 | 22.3, 311.7 | match |
| 1020 | Calef | Gale crater | "center of the final MSL landing ellipse at 137.4019° longitude and -4.5965° latitude" | -4.5965, 137.4019 | -4.5965, 137.4019 | match |
| 1021 | Hill | Western Noachis Terra chlorides | Table 1 "Landing Site ... Coordinates (Center) 350.5785°E, -37.4214°N"; Figure 1 "exploration zone (white), centered at 350.5°E, -37.2°N" | landing site -37.4214, 350.5785; zone centre -37.2, 350.5 | -37.4214, 350.5785 | match with the landing site; the stated ZONE centre differs by 0.22 deg = 13.6 km |
| 1022 | Yun | Gale crater (Aeolis Palus) | "Latitude and Longitude of the proposed EZ: 4.6°S 137°E" | -4.6, 137.0 | -4.6, 137.0 | match |
| 1023 | Mitchell | Plateau south of eastern Valles Marineris | "The equatorial site presented here (-18.83°N, 310.79°E, Figure 1)" | -18.83, 310.79 | -18.83, 310.79 | match |
| 1024 | Calla | (microwave remote sensing, print only) | none | - | - | no zone |
| 1025 | Michalski | McLaughlin crater | "impact crater located at 337.6E, 21.9 N" (crater; landing zone is on the crater floor) | 21.9, 337.6 | 21.9, 337.6 | match (crater coordinate, no separate centre in text) |
| 1026 | Ori | South of Firsoff crater | "centered at 0° 23' 28"N, 8° 21' 45" W" | 0.3911, 351.6375 | 0.391, 351.638 | match |
| 1027 | Mangold | Ismenius Cavus | "this site (located 33°49'N, 17°10'E, elevation -3450 m, with Exploration zone of 60*70 km)" | 33.8167, 17.1667 | 33.817, 17.167 | match |
| 1028 | Stillman | Hale crater | "Our proposed LS (35.30S, 323.14E, elevation of 1621 m)" | -35.30, 323.14 | -35.30, 323.14 | match |
| 1029 | Westenberg | Copernicus crater | "Terra Sirenum ... at 49.2°S and 169.2°W" (crater, about 300 km wide) | -49.2, 190.8 | -49.2, 190.8 | match (crater coordinate, no separate centre) |
| 1030 | Cohen | SW Meridiani Planum | no coordinates anywhere in the text; Figure 1 map has no grid | - | not listed | not in our list; no centre in text |
| 1032 | Ackiss | Huygens crater | "peak ring structure on Mars centered at 13.5°S, 55.5°E ... diameter of ~470 km" | -13.5, 55.5 (crater centre) | -13.5, 55.5 | match with the text, but it is the crater centre and NOT a zone centre; see note 1 |
| 1033 | Head | Deuteronilus Mensae (DBDM) | "Exploration Zone (EZ) (39.11° N, 23.199° E)" | 39.11, 23.199 | 39.11, 23.199 | match |
| 1034 | Mustard | Jezero crater watershed | "The center of the Exploration Zone is 17.747° N 77.037° E" | 17.747, 77.037 | 17.747, 77.037 | match |
| 1035 | Gallegos | Mesopotamia, east Hellas rim | "The proposed EZ (94.02E, 35.352S)" | -35.352, 94.02 | -35.352, 94.02 | match |
| 1036 | Mojarro | Western Coprates Chasma | "exploration zone is centered atop an inferred tilted fault block ... 293.367°E -11.684°N" | -11.684, 293.367 | -11.684, 293.367 | match |
| 1037 | Levy | Hellas rim | "Located at 39.05° S, 101.91° E, the Hellas Rim EZ" | -39.05, 101.91 | -39.05, 101.91 | match |
| 1038 | Rice | Eastern rim of Hellas | "200 km diameter Exploration Zone centered near 40°S; 104°E" | -40.0, 104.0 | -40.0, 104.0 | match |
| 1039 | Fries | (martian halite, poster) | says it does not single out "a specific site" | - | - | no zone |
| 1040 | Montano | Gale crater | only "a near-equatorial latitude of 4° S"; landing site is a black diamond in Figure 1, no grid | - | not listed | not in our list; no centre in text |
| 1041 | Lynch | Columbus crater | "Columbus crater ... (29° S, 166° W), is 110 km in diameter" (crater; landing site is in the north-east of the floor) | -29.0, 194.0 | -29.0, 194.0 | match (crater coordinate, no separate centre) |
| 1042 | Wilkinson | SW Sinus Meridiani | "EZ: SW Sinus Meridiani, centered 6.4335degW 2.2526degS" | -2.2526, 353.5665 | -2.2526, 353.5665 | match |
| 1043 | Kerber | Apollinaris Sulci | "candidate human landing site at Apollinaris Sulci (12°40' S, 176°40' E)" (Figure 1 caption) | -12.6667, 176.6667 | -12.667, 176.667 | match |
| 1044 | Plaut | Deuteronilus Mensae | "latitude 39-43 deg. N, longitude 20-24 deg. E" (limits only); figure grid lines 40°N, 42°N, 20°E, 22°E, 24°E | box midpoint 41, 22; circle centre read off the figure about 41.0, 22.2 | not listed | not in our list; no centre in text (figure only) |
| 1045 | Hamilton | Ausonia Cavus | "Figure 1- Ausonia Caves (32.0S, 96.5E)" (figure caption) | -32.0, 96.5 | -32.0, 96.5 | match |
| 1045 | Hamilton | Kasei Valles | "Figure 2 - Kasei Valles (24.81N, 287.37E)" (figure caption) | 24.81, 287.37 | 24.81, 287.37 | match |
| 1046 | Rice | Gusev crater - Apollinaris Sulci | "200 km diameter Exploration Zone centered near 13°S; 175°E" | -13.0, 175.0 | -13.0, 175.0 | match |
| 1047 | Johnstone | (balloon neutron spectrometer, print only) | none | - | - | no zone |
| 1048 | Sibille | Aram Chaos | "EZ coordinates: 2° 25' N, 20° 02' W" | 2.4167, 339.9667 | 2.417, 339.967 | match |
| 1049 | Oosthoek | Holden crater (GIS method, poster) | no coordinates; "Holden crater is the most promising" | - | not listed | not in our list; no centre given (method paper) |
| 1050 | Lee | Noctis Landing | "Landing Site Coordinates: ... 6° 29' 38.33" S, 92° 27' 12.34" W" | -6.4940, 267.5466 | -6.494, 267.547 | match |
| 1051 | Gupta | Hypanis delta, Xanthe Terra | no coordinates in text; Figure 1 has ticks 11 N, 13 N, 314 E, 316 E | circle centre read off the figure about 11.8, 314.4 | not listed | not in our list; no centre in text (figure only) |
| 1052 | Skinner | Hadriacus Palus and Cavi | "Exploration zone (centered at 77.47E, -26.84N)" (Figure 1 caption) | -26.84, 77.47 | -26.84, 77.47 | match |
| 1053 | Gallegos | Protonilus Mensae | "The proposed EZ (48.062E, 42.187N)" | 42.187, 48.062 | 42.187, 48.062 | match |
| 1054 | Clifford | Eastern outlet of Valles Marineris | "The proposed landing site is located at the eastern end of Vallis Marineris (-4.1°, -35.2°)" | -4.1, 324.8 | -4.1, 324.8 | match (see note 3) |
| 1055 | Conrad | (environmental monitoring, poster) | none | - | - | no zone |
| 1057 | Clarke | Southern edge of Meridiani, Endeavour | "Longitude 4°31'2.33"W, Latitude 3°10'26.25"S" | -3.1740, 355.4827 | -3.174, 355.483 | match |
| 1058 | Lee | (Haughton-Mars Project, Devon Island, Earth; poster) | "75° 26' N, 89° 52' W" is on Earth | - | - | no zone |

Totals: 51 abstracts. 43 list entries checked, 43 match the written words. 5 site abstracts not in our list (1030, 1040, 1044, 1049, 1051). 5 abstracts propose no zone (1024, 1039, 1047, 1055, 1058).

## (b) Zones that are not in our list

| # | First author | Session | Zone | Coordinates |
|---|---|---|---|---|
| 1030 | Cohen and Seibert | oral, Equatorial II | "southwestern Meridiani Planum" | None in text; the figure has no grid. The circle is drawn between Bopolu and Iazu craters, south-west of Endeavour. My own rough placement from the usual positions of those craters (not from the abstract) is about 3.0 S, 354.4 E, good to perhaps 0.3 degree. The drawn circle is about 60 km in radius, not 100. |
| 1040 | Montano et al. | oral, Equatorial II | Gale crater | None in text except "latitude of 4° S". Figure: landing site on the crater floor north-west of Mount Sharp, about 10 km west of the Curiosity traverse; no grid. The text speaks of a "100 km-diameter" zone. It is close to Calef's Gale site, which is in our list. |
| 1044 | Plaut | oral, High-Latitude I | Deuteronilus Mensae | Text gives only limits: "latitude 39-43 deg. N, longitude 20-24 deg. E" (midpoint 41 N, 22 E). Reading the circle off the figure's grid lines gives about 41.0 N, 22.2 E; the landing site about 41.0 N, 22.4 E (good to about 0.2 degree). This is about 123 km from Head's Deuteronilus centre (39.11 N, 23.199 E), so it is a different zone. |
| 1051 | Gupta et al. | oral, Equatorial III | Hypanis delta, northern Xanthe Terra | None in text. Reading the circle off the figure's tick marks (11 N, 13 N, 314 E, 316 E) gives about 11.8 N, 314.4 E (good to about 0.1-0.2 degree). |
| 1049 | Oosthoek et al. | poster | Holden crater | None. A GIS method paper; it reports Holden as the best area found and gives no coordinates. Weak as a "proposal". |

Extra landing sites inside abstracts we already list (not separate entries today):
- 1032 Huygens: the figure shows two landing sites, each with its own 100-km circle (note 1).
- 1009 Mawrth Vallis: the figure shows "Landing Site 1" and "Landing Site 2", each with its own circle, about 65 km apart; no coordinates for either.
- 1010 Nili Fossae: an "Alternate Landing Zone" "about 67 miles ENE of the primary LZ"; its reference image is "centered about 21.75°N 78.95°E" (about 111 km from the primary site).
- 1002 Barker: names other higher-latitude sites that "will need to be considered" ("49°N, 126°E; 49.5°N, 160°E; and 47°N, 13°W"). These are not proposed zones.

## (c) What the program says about the total count

- The saved meeting page, program page, program.pdf, agenda.pdf, session listings and author index do NOT state a number of proposals or zones anywhere. I searched them for "47", "proposal", "candidate", "submitted" and found no count.
- What can be counted from them: 51 abstracts (1002, 1005-1012, 1015-1030, 1032-1055, 1057, 1058; the author index links the same 51). 45 oral talks in six sessions (Equatorial I: 5, II: 12, III: 8, IV: 5; High-Latitude I: 8, II: 7), 4 posters, 2 print-only.
- Each of the 45 oral talks proposes a site. Two of them propose two zones each (1011 Viola: Erebus Montes and Acheron Fossae; 1045 Hamilton: Ausonia Cavus and Kasei Valles). 45 + 2 = 47. This reproduces the commonly quoted 47, but it is my count, not a statement by the workshop.
- Our list has 43 = 47 minus the four oral proposals in section (b). Adding the Holden poster would make 48.
- The meeting page links a "Notes/Polling spreadsheet" and an "Exploration Zone Rubric" that were not saved; an official count may be there.

## (d) Other things that looked wrong or need a note in our list

1. 1032 Huygens crater (entry -13.5, 55.5). The words are quoted correctly, but they give the centre of a 470-km crater. The abstract gives no zone centre in text. Its Figure 1 shows two landing sites, each inside its own 100-km circle, both away from the crater centre. Measured on the figure with its 100-km scale bar (rough, perhaps +/-30 km, because I had to judge the crater centre from the rim): Landing Site 1 is about 90 km north of the crater centre (roughly 12.0 S, 55.7 E); Landing Site 2 is about 120 km east-south-east (roughly 14.8 S, 57.1 E). A 100-km disc at the crater centre therefore covers only part of either proposed zone. The entry should be marked as "crater centre, zone centre in figure only", or replaced after a proper georeferenced reading of the figure.
2. 1021 West Noachis Terra (entry -37.4214, 350.5785). This is the centre of the 3-km landing site (Table 1). The same abstract says the exploration zone is "centered at 350.5°E, -37.2°N" (Figure 1 caption, and the same pair is given for the chloride deposits in the first sentence). The two are 13.6 km apart. Small against 100 km, but the entry's own words should say "landing site", or the value should change to -37.2, 350.5 if the zone centre is wanted.
3. 1054 Eastern Valles Marineris outlet (entry -4.1, 324.8). Matches the landing site. In the same sentence the abstract gives the zone limits as "latitudes: -3.0° to -6.2°, longitudes: -36.7° to -33.6°", whose midpoint is -4.6, -35.15 (324.85 E), about 30 km south of the stated landing site. The abstract is not consistent with itself; keep the landing site and note it. The pair is written "(lat, lon)" with negative = west; the limits in the same sentence confirm that order.
4. 1009 Mawrth Vallis (entry 24.3, 340.8). The words describe the clay plateau ("near"), not a zone centre, and the figure shows two candidate landing sites with two circles and no coordinates. Fine as an approximate value; it should not be described as a stated centre.
5. Crater coordinates used as zone centres because the abstract gives nothing else: 1008 Gusev (already flagged in our list), 1025 McLaughlin, 1029 Copernicus (crater about 300 km wide, so the zone position inside it is not fixed by the abstract), 1041 Columbus (landing site is in the north-east of the floor of a 110-km crater). The values match the text; only the meaning differs.
6. Labels. "Equatorial Valles Marineris" (1023): the abstract's site at 18.83 S lies on the plateau south of the canyon (its Figure 1 shows the circle below Valles Marineris), so "south of eastern Valles Marineris" is a more accurate label. "Mid-latitude ice, Amazonis" (1018): the abstract itself says "Amazonis Planitia region", so the label follows the source.
7. Coordinates that sit only in a figure caption (still part of the abstract, all match): 1017 Cerberus, 1043 Apollinaris Sulci, 1045 both zones, 1052 Hadriacus Palus. 1021's zone centre is also in a caption.
8. The header text of the file says Deuteronilus Mensae (Head) was taken as "the proposal that states an explicit centre". That holds: the other Deuteronilus proposal (1044 Plaut) gives only limits and a figure. But Plaut's zone is absent from the EZ list.
9. Selection rule A in the header ("Every 2015 Exploration Zone inside which a rover has since driven ... Four zones") does not match the list as it stands, because several listed zones contain a rover landing point within 100 km (distances from the LANDED coordinates in the same file): Gale has Calef 2.4 km and Yun 26.1 km (plus Montano, not listed); Meridiani has Wilkinson 56.6 km and Clarke 94.0 km (plus Cohen, not listed); Gusev has Longo 6.2 km and Rice 97.0 km. The wording should say one zone was taken per rover site, and why.
10. Minor: 1016 gives a second pair, "The center of the image has the coordinates close to 1°28'S; 157°20'E" (12.7 km from the landing point). Our list correctly uses the landing point. 1052's body text prints "Hadriacus Palus (77.30°E, 27.25°N)" without the minus sign; that is the abstract's own typo and does not affect our value.
11. "once"/"twice": every one of the 43 values has now been read again in the abstract text in this pass.
