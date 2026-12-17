# mccleaf2021: Foam fractionation removal of multiple per- and polyfluoroalkyl substances from landfill leachate

Source: McCleaf P., Kjellgren Y., Ahrens L. AWWA Water Science 2021, e1238.
Text file: 01_literature\pdf_text\model_testing\AWWA Water Science - 2021 - McCleaf - Foam fractionation rem.txt
Page references "p. N text" use the "=== PAGE N ===" tags (journal pages 1-14). Values marked "~" or "(read from Fig. N, approx.)" are read off PDF renders (PDF pp. 7-8). Supporting Information (Tables S1-S7, Figs S1-S9) is not available here.

## Conditions (water chemistry + operation)

### Leachate source
- Hovgarden landfill, Uppsala, Sweden. Sampled at inlet chamber to the leachate treatment plant (p. 3, Sec. 2.1).
- Collection dates: 28 Apr, 11 May, 18 May, 3 Jun 2020 (p. 3).
- Stored in 25 L HDPE containers, dark, ~18 C. Storage 1-10 days (batch) and 1-2 days (continuous) (p. 3).
- Leachate diluted with Milli-Q to 50% and 25% for some batch tests (p. 4).

### Untreated leachate (p. 5-6, text averages; Table S2 in SI)
| Parameter | Value | Source |
|---|---|---|
| Total PFAS (batch + continuous average) | 6200 ng/L | p. 5 |
| PFOS (average) | 2500 ng/L (40% of total) | p. 5 |
| PFOA (average) | 1800 ng/L (29% of total) | p. 5 |
| PFCA / PFSA / precursors share | 48% / 49% / 3% | p. 5 |
| Initial PFAS, batch tests (Fig. 2) | 1100-3500 ng/L | p. 6 caption |
| Initial PFAS, Fig. 3 | 2300-3100 ng/L | p. 7 caption |
| Initial PFAS, Fig. 4 | 1100-15,300 ng/L | p. 7 caption |
| Initial PFAS, Fig. 5 | 2400-5600 ng/L | p. 8 caption |
| Initial PFAS, continuous (Fig. 6) | 3200-25,200 ng/L | p. 9 caption |

### General water chemistry (text averages, Table S3 in SI, p. 6)
| Parameter | Value | Source |
|---|---|---|
| Total organic concentration (as printed) | 42 mg/L | p. 6 |
| Conductivity (as printed) | 570 mS/cm (see note below) | p. 6 |
| Ammonia | 51 mg/L | p. 6 |
| Total iron | 3.9 mg/L | p. 6 |
| Bicarbonate | 1200 mg/L | p. 6 |
| pH | 7.7-7.8 (test averages) | Fig. 2-6 captions |
| Temperature | 17-19 C (test averages) | Fig. 2-6 captions |
| Ca, Mg, hardness, sulfate | Not reported in text | - |

Note: conductivity "570 mS/cm" in the text is implausible for leachate at these test conditions (test-series initial conductivities 1.6-15 mS/cm in figure captions). Probably a unit or scale error (possibly uS/cm). Reported as printed.

### Column and gas
- Acrylic column, inner diameter 27 mm, height 2 m (p. 3, Sec. 2.2).
- Oil-free air via membrane diffuser (Xylem Silver Series II). Airflow measured by rotameter (ZYIA FL3-1) (p. 3).
- Air flow expressed per column area: L min^-1 m^-2 (p. 4, Tables 1-2).
- Batch: column filled to 0.5 m (text: "1.2 L") or 1.0 m ("2.4 L") (p. 4). Inconsistent with 27 mm ID (0.5 m gives ~0.29 L). Flag.
- Continuous: counter-current air and water flow; contact time CT = volume / flow (Eq. 5, p. 5). Air-to-feed ratio AFR = Qair / Qwater (Eq. 6, p. 5).
- Foam removal with vacuum pump through a sampling port (p. 4).
- Batch run length: minimum 60 min. Sampling at 5, 10, 20, 40, 60 min (p. 4).

### Test parameters
Table 1, batch test parameters (p. 4):
| Parameter | Level(s) | Notes |
|---|---|---|
| Air flow, water height 0.5 m (L min^-1 m^-2) | 3500, 7000 | |
| Air flow, water height 1.0 m (L min^-1 m^-2) | 3500, 7000, 10,500 | |
| FeCl3 coagulant (g Fe3+ L^-1) | 0.025, 0.050, 0.100 | at 3500 L min^-1 m^-2 |
| Conductivity (mS/cm) | 5.0, 7.7, 10.0 | at 3500 and 7000 L min^-1 m^-2 |

Table 2, continuous test conditions (p. 4): water height 1.0 m; air flow 7000 L min^-1 m^-2; contact time 5, 10, 20 min.

Coagulant: Kemira Pix 311, FeCl3 37-44% (p. 4).
Ionic strength: table salt (NaCl with iodine and anti-caking agent) added to raise conductivity by 50% and 100% (p. 4). Measured values in the text are different from Table 1 (see Fig. 4 below).

### Analysis
- LC-MS/MS at ALS Scandinavian (Stockholm). 32 PFAS analysed (Table S1, SI). Blank, spike and duplicate per 20 samples (p. 5).
- Values below LOD set to LOD/2 for removal calculations (p. 5).
- PFBA, MeFOSAA, EtFOSAA exceeding influent concentration set to influent value (removal 0%) (p. 5).
- Duplicate untreated leachate variation: 7% (p. 5).

## Partition / enrichment / removal data

### Equations used (p. 5-6)
- Eq. (1) removal efficiency (%) = 100 (1 - C / C0), C = batch or exit concentration (ng/L), C0 = initial concentration (ng/L).
- Eq. (2) foamate-to-feed ratio FWR (%) = V_foamate / V_leachate,initial.
- Eq. (3) foamate enrichment factor E = C_foamate / C0. Printed with "%" label but used as a ratio.
- Eq. (4) PFAS recovery R (%) = (C_foamate x V_foamate) / (C_initial x V_initial).
- Eq. (5) contact time Ct = Volume / Flowrate (min).
- Eq. (6) air-to-feed ratio AFR = Qair / Qwater (L_air / L_leachate).

### Batch, no additives (8 tests, 34 samples; p. 6 and Fig. 2)
| Parameter | Value | Source |
|---|---|---|
| Total PFAS removal range | 72-86% | p. 6 |
| Minimum total PFAS removal, first 10 min | 70% | p. 6 |
| PFAS captured in first 0-5 min | ~67% of total mass | p. 6 |
| Foamate-to-feed ratio, average (batch) | 21% (Table S6, SI) | p. 6 |
| Enrichment factor, average all PFAS (batch) | 2.9 | p. 6 |
| Theoretical enrichment (all removed PFAS in foam) | 3.7 | p. 6 |
| Mass balance (treated leachate vs foamate), average | 0.72 | p. 6 |
| Conditions (Fig. 2) | H 0.5 and 1.0 m; Qa 3500-10,500 L/min/m2; conductivity 1.6-5.7 mS/cm; temp 18 C; pH 7.8 | p. 6 |

### Average removal vs chain length, no additives (Table 3, p. 9)
Based on 8 batch and 5 continuous tests, n = 44 samples; avg conductivity 5.0 mS/cm, temp 18 C, pH 7.7, PFAS 1100-25,200 ng/L.

| PFAS | Chain (C) | Avg removal (%) | SD | RSD (%) |
|---|---|---|---|---|
| PFBA | C3 | 38 | 31 | 82 |
| PFPeA | C4 | 30 | 20 | 67 |
| PFHxA | C5 | 66 | 24 | 36 |
| PFHpA | C6 | 93 | 7 | 8 |
| PFOA | C7 | 99 | 1 | 1 |
| PFNA | C8 | 76 | 17 | 22 |
| PFDA | C9 | 39 | 38 | 97 |
| Sum PFCA | - | 77 | 8 | 10 |
| PFBS | C4 | 60 | 26 | 43 |
| PFPeS | C5 | 73 | 27 | 37 |
| PFHxS | C6 | 97 | 2 | 2 |
| PFHpS | C7 | 64 | 29 | 45 |
| PFOS | C8 | 98 | 2 | 2 |
| Sum PFSA | - | 94 | 4 | 4 |
| 6:2 FTSA | C6 | 90 | 9 | 10 |
| FOSA | C8 | 32 | 41 | 128 |
| MeFOSAA | C8 | 11 | 24 | 218 |
| EtFOSAA | C8 | 40 | 34 | 85 |
| Sum precursors | - | 68 | 20 | 29 |
| Total PFAS | - | 83 | 7 | 8 |

Groupings in text (p. 9): >=90% for PFOA, PFOS, PFHxS, PFHpA, 6:2 FTSA; 80-50% for PFNA, PFPeS, PFHxA, PFHpS, PFBS; 50-20% for EtFOSAA, PFBA, PFDA, FOSA, PFPeA, MeFOSAA. Conclusions (p. 11) quote slightly different ranges (e.g. "approximately 50-80%"; "0-50%"). Flag as inconsistent wording.

### Air flow and water depth, batch (Fig. 3, p. 7; approx.)
Conditions: n = 5, 19 samples; avg conductivity 5.6-5.7 mS/cm; temp 17 C; pH 7.8; PFAS 2300-3100 ng/L.

| Air flow (L min^-1 m^-2) | H = 0.5 m, removal (%) | H = 1.0 m, removal (%) | Source |
|---|---|---|---|
| 3500 | ~76 | ~76 | Fig. 3 (approx.); text "76%" |
| 7000 | ~83 | ~83 | Fig. 3 (approx.); text uses "7500" |
| 10,500 | not tested | ~83 | Fig. 3 (approx.); text "83%" |

Text: max average removal 83% for both heights at "7500 L min^-1 m^-2" (text value; table and figure use 7000). No further increase from 7000 to 10,500 at H = 1.0 m. Water-depth difference <1% (p. 7).

### Conductivity / ionic strength, batch (Fig. 4, p. 7; approx.)
Conditions: n = 6, 21 samples; H = 1.0 m; Qa 3500 and 7000 L min^-1 m^-2; temp 18 C; pH 7.7; PFAS 1100-15,300 ng/L.

| Qa (L min^-1 m^-2) | Conductivity (mS/cm) | Removal (%) | Source |
|---|---|---|---|
| 3500 | ~5.7 | ~76 | Fig. 4; text "approximately 75%" |
| 3500 | ~8.1 | ~93 | Fig. 4; text "approximately 93%" |
| 3500 | ~11 | ~92 | Fig. 4; text "93%" |
| 7000 | ~1.6 | ~78 | Fig. 4; text "78%" |
| 7000 | ~3.0 | ~85 | Fig. 4; text "85%" |
| 7000 | ~5.7 | ~82 | Fig. 4 (approx.) |

Text: removal did not increase further at highest conductivities (plateau) (p. 7).

### FeCl3 coagulant, batch (Fig. 5, p. 8; approx.)
Conditions: n = 4, 13 samples; H 1.0 m; Qa 3500 L min^-1 m^-2; initial conductivity 5.7 mS/cm; temp 18 C; pH 7.8; PFAS 2400-5600 ng/L.

| Fe3+ dose (g Fe3+ L^-1) | Removal (%) | Source |
|---|---|---|
| 0 | ~75 | Fig. 5; text "75%" |
| 0.025 | ~83 | Fig. 5 (approx.) |
| 0.05 | ~88 | Fig. 5; text "88%" |
| 0.1 | ~88 | Fig. 5; text "88%" |

Greatest per-compound gains with Fe3+ vs batch without Fe (text p. 8): FOSA +65%, PFDA +62%, EtFOSAA +45%, PFHpS +36%, MeFOSAA +28%.

### Continuous flow, no additives (Fig. 6, p. 9; text p. 8)
Conditions (Fig. 6 caption): n = 5, 20 samples; H 1.0 m; air flow 3500 L min^-1 m^-2 (caption) vs 7000 in Table 2 (inconsistent, flag); conductivity 5.3-5.4 mS/cm; temp 19 C; pH 7.7; PFAS 3200-25,200 ng/L.

| Parameter | Value | Source |
|---|---|---|
| Removal range, total PFAS | 73-97% | p. 8 |
| AFR (L_air/L_leachate) | 4, 8, 16 | p. 8 |
| Contact time | 5, 10, 20 min | p. 8 |

Text: increasing contact time did not increase removal (p. 8). Per-compound continuous values are in Table S5 and Fig. S6 (SI). The per-compound percentages quoted in the text (p. 8) are from Dai et al. (2019) for comparison, not from this study.

### Batch vs continuous (p. 10; Table S7, SI)
| Mode | Average total PFAS removal (%) | Source |
|---|---|---|
| Batch (two comparable tests) | 76 | p. 10 |
| Continuous (two comparable tests) | 81 | p. 10 |

Averages for both modes for PFOA, PFOS, PFHxS, PFHpA: at least 98%, 96%, 95%, 90% (p. 10).

### Overall
- Average removal of all PFAS 83% (Table 3, p. 9).
- PFSA 94% vs PFCA 77% (p. 9).
- PFOS >98%; PFOA 99% (p. 9).
- Removal not correlated with chain length or air-water partitioning coefficient (Kaw) (p. 9-11).

## Salt / cation / pH / co-surfactant series (numbers only)

### Conductivity (salt) series, batch (Fig. 4 numbers; repeated from above)
- Qa 3500: 5.7 -> ~76%; 8.1 -> ~93%; 11 -> ~92% (approx.).
- Qa 7000: 1.6 -> ~78%; 3.0 -> ~85%; 5.7 -> ~82% (approx.).
- Salt added: NaCl (table salt) to raise conductivity by 50% and 100% (Methods, p. 4). Table 1 conductivity levels 5.0, 7.7, 10.0 mS/cm. Measured levels in text differ (5.7, 8.1, 11). Flag.

### Fe3+ (FeCl3) series, batch (Fig. 5)
- 0 g/L: ~75%; 0.025 g/L: ~83%; 0.05 g/L: ~88%; 0.1 g/L: ~88% (approx. for 0.025 and 0.1).

### pH series
No pH series. pH held at 7.7-7.8 in all tests.

### Co-surfactant series
None added.

## Fitted models and parameters

- No fitted isotherm, rate constant or regression model is reported.
- Eqs (1)-(6) are definitions only (see Partition section).
- Air-water partitioning coefficient Kaw is shown in Fig. S7 (SI). Text: removal not correlated with Kaw (p. 9). No values in main text.

## Not available / in SI / garbled

- Table S1 (32 PFAS list), Table S2 (untreated leachate PFAS per run), Table S3 (general water chemistry), Table S4 (per-run batch data), Table S5 (continuous per-run), Table S6 (FWR and enrichment), Table S7 (batch vs continuous per compound). Not available here.
- Fig. S1 (continuous setup), Figs S2-S9 (per-compound, time, chain-length), Fig. 5 in SI (Fe3+ per-compound). Not available.
- Per-run removal values for individual PFAS: in SI.
- Fig. 2-6 values read at low resolution (approx.).
- Fig. 8 (batch vs continuous per chain length) shown in figure only.
- Conductivity "570 mS/cm" (p. 6) implausible; probable unit error.
- Batch column volume inconsistent with 27 mm ID (p. 3-4).
- Air-flow value for depth/air test: text "7500 L min^-1 m^-2" vs table/figure "7000".
- Continuous air flow: caption 3500 vs Table 2 7000 L min^-1 m^-2.
- Coagulant: "Fe+2" in Conclusions (p. 11) vs FeCl3 (Fe3+) in Methods and text.
- Table 1 conductivity levels (5.0, 7.7, 10.0) differ from measured levels in Fig. 4 (5.7, 8.1, 11).
- Removal grouping ranges differ between Sec. 3.7 (p. 9) and Conclusions (p. 11).
- Fig. 4 Qa 7000 point at 5.7 mS/cm (~82%) is read off the figure only.
