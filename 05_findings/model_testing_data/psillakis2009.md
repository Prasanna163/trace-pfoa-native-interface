# psillakis2009: Enrichment Factors of Perfluoroalkyl Oxoanions at the Air/Water Interface

Source: Psillakis, Cheng, Hoffmann, Colussi. J. Phys. Chem. A 2009, 113, 8826-8829 (PDF in 01_literature/MODEL TESTING/jp902795m.pdf). Page numbers are journal pages (8826-8829).

## Conditions

- **Method:** solutions pneumatically nebulised; the surface-enriched microdroplets (sampled at the orthogonal port) are analysed by direct infusion MS (HP-1100 MSD). The text calls the technique "thermospray" on p. 8826 and "ESI-MS" on p. 8827. Relative anion abundance in the sampled nanodroplets is taken as a measure of interfacial enrichment (p. 8827).
- **Instrument settings (p. 8827):** drying gas 10 L min-1; drying gas temperature 340 C; nebuliser pressure 28 psi; capillary voltage 3.5 kV; fragmentor 80 V; infusion 50 uL min-1.
- **Solutions:** 1 uM in each anion unless stated (p. 8827 text, Fig. 2-3); 1 mM stock prepared in Milli-Q water. Fig. 1 solutions at pH 6.0 with 2 uM dodecyl sulfate (DS-) reference. Fig. 2 at pH 7. Fig. 4 with 100 uM NaCl (open symbols) or 1-octanol saturation (open symbols).
- **Linear range:** MS signal linear with concentration 0.1-5 uM (p. 8827).
- **Enrichment factor definition** (Eq. 1, p. 8827): f(i) = sum_j S_i,j / (S_79 + S_81), where the sum runs over the ions from species i (for example M and M-CO2 for carboxylates). Reference is Br- (f(Br-) = 1). The authors call these lower bounds, since Br- is slightly enriched relative to Cl-.
- **Replicates:** repeatability < 2.5 %, reproducibility < 4 % RSD; duplicates or more averaged (p. 8827).
- **Temperature:** solution temperature not stated. 300 K is used for the theoretical ratio (p. 8828).
- **Chain lengths measured:** F(CF2)nSO3- (n = 4, 6, 8) and F(CF2)nCO2- (n = 3-8, plus shorter; Fig. 3 shows n = 1-8).

## Data tables

No table of f values in the main text. Table S1 (Supporting Information, which gives the full f values behind Fig. 3) is not in the files. Main-text numeric results:

| Quantity | Value | Conditions | Source |
|---|---|---|---|
| f[F(CF2)nSO3-] as n -> infinity | ~2.3 x f[F(CF2)nCO2-]; ~190 f(Br-) (text, "f[SO3-] ~2.3 f[CO2-] ~190 f(Br-)") | 1 uM, pH 6-7 | p. 8828 text |
| f[F(CF2)nSO3-], asymptote (abstract wording) | "~2 f[CO2-] ~200 f(Br-)" | same | p. 8826 abstract |
| f[CF3SO3-] / f[CH3SO3-] | 5.7 | 1 uM, pH 6-7 | p. 8828 text (Table S1 cited) |
| f[CF3COO-] / f[CH3COO-] | 3.0 | same | p. 8828 text (Table S1 cited) |
| f[F(CF2)8CO2-] / f(CF3CO2-) | "exceeds ~28" (compared with predicted value printed as 2.7^7 = 1244) | | p. 8828 text |
| Experimental f ratio per CF2, 3 <= n <= 8 | 1.16 (predicted 2.7 at 300 K) | | p. 8828 text |
| Free energy from experimental ratio, Delta G_B->S(CF2) | -0.74 kJ mol-1 (predicted -5.06 kJ mol-1) | 300 K | p. 8828 text |
| Delta G_B->AIR(CF2) (group contribution) | -2.74 kJ mol-1 (ref. 71) | | p. 8828 text |
| Delta G_AIR->S(CF2) (group contribution) | -2.32 kJ mol-1 | | p. 8828 text |
| Predicted Delta G_B->S(CF2) | -2.74 - 2.32 = -5.06 kJ mol-1 | | p. 8828 text |
| Inflection in log f vs n (carboxylates) | 4.32 kJ mol-1 increase in Delta G_B->S(CF2) beyond n ~ 3 | | p. 8828 text |
| Ionic radii (for sulfonate vs carboxylate) | R(SO3^2-) 200 pm vs R(CO3^2-) 178 pm; R(HSO3-) 170 pm vs R(HCO3-) 156 pm | ref. 69 | p. 8828 text |

## Fitted parameters reported by the authors

- **Proportionality** (Eq. 2, p. 8828): f(i) proportional to K_i = x_i^S / x_i^B, the interfacial-to-bulk mole-fraction partition coefficient.
- **Free-energy relation** (Eq. 3, p. 8828): log f(i) proportional to Delta G_B->S^0(i) / (4.6 kT).
- **Homologue model** (Eq. 4, p. 8828): Delta G_B->S^0[F(CF2)nCO2-] = Delta G_P^0 + n Delta G_B->S^0(CF2).
- **Predicted slope** (p. 8828): f[F(CF2)nCO2-] / f[F(CF2)(n-1)CO2-] = exp[Delta G_B->S^0(CF2) / (2 kT)] = 2.7 at 300 K.
- **Experimental slope** (p. 8828): 1.16 for 3 <= n <= 8, corresponding to Delta G_B->S^0(CF2) = -0.74 kJ mol-1.
- No least-squares parameter fit is reported beyond these derived free-energy values.

## pH / salt effects (numbers only)

- **pH:** only pH 6.0 (Fig. 1) and pH 7 (Fig. 2) used. No pH dependence measured.
- **100 uM NaCl** (Fig. 4, p. 8828): text says electrolyte "tends to depress f's for the shorter, least-enriched homologues and enhance those for higher members of both carboxylate and sulfonate classes." Numbers in Fig. 4 only (see figure section).
- **1-octanol saturation:** similar trend to NaCl (p. 8828 text).
- **Competition:** 100 uM simple anions expected to crowd interface; no numeric beyond Fig. 4.

## Figure-only data (approximate)

- **Fig. 3** (p. 8827): log f vs n. The log base is not printed; base 10 is consistent with the text (f ~ 190 corresponds to log ~ 2.28). Read from Fig. 3, approx. (plus or minus 0.05):
  - Sulfonates (red/grey-red): about 2.12 at n = 4, about 2.25 at n = 6, about 2.27 at n = 8 (f about 130, 180, 185). A sulfonate point near log f ~ 1.25 at n ~ 1 is visible but its marker assignment is uncertain (low confidence).
  - Carboxylates (grey-blue, odd and even homologues differentiated by markers): about 0.45 at n = 1; about 1.37 at n = 2; about 1.65 at n = 3; about 1.55 at n = 4; about 1.65 at n = 5; about 1.75 at n = 6; about 1.75-1.85 at n = 7; about 1.92 at n = 8 (f about 80). Low confidence on odd-n markers.
  - Dashed reference line "Sth" (predicted slope from Goss data) is a model line, not data.
- **Fig. 1** (p. 8827): ratio S(F(CF2)nSO3-) / S(DS-) vs [F(CF2)nSO3-] (0-5 uM), linear with R^2 > 0.99. Slopes not printed. Read from Fig. 1, approx.: about 100 at 5 uM for 6-PFS and 8-PFS; about 80 at 5 uM for 4-PFS.
- **Fig. 2** (p. 8827): ESI spectrum of an equimolar 1 uM multianion solution at pH 7, normalised to S(79) + S(81) = 1. Intensities are shown as the dataset; the table of intensities is in SI.
- **Fig. 4** (p. 8828): log f for selected 1 uM F-surfactants without (filled) and with (open) 100 uM NaCl and 1-octanol saturation. The caption merges the NaCl and octanol conditions into one open series, so the two cannot be separated from the figure. Read from Fig. 4, approx. (plus or minus 0.05):
  - 3-PFC (n = 3, carboxylate): filled about 1.64; open about 1.59.
  - 5-PFC: filled about 1.78; open about 1.84.
  - 7-PFC: filled about 1.86; open about 1.99.
  - 4-PFS (n = 4, sulfonate): filled about 2.12; open about 2.02.
  - 6-PFS: filled about 2.18; open about 2.17.
  - 8-PFS: filled about 2.14; open about 2.18.
- **Fig. 5** (p. 8828): schematic of anti and gauche perfluorobutanoate at the air/water interface. Not data.

## Not available / garbled

- **Table S1** (full f values for all homologues; the main data behind Fig. 3) is in the Supporting Information, not in the files. Only the Fig. 3 approximations above are available.
- **Asymptote grouping is ambiguous:** abstract "f[SO3-] ~ 2 f[CO2-] ~ 200 f(Br-)" vs text "f[SO3-] ~ 2.3 f[CO2-] ~ 190 f(Br-)". The Fig. 3 reading (sulfonate n = 8 about 186, carboxylate n = 8 about 80) favours reading ~190 and ~200 as sulfonate values. Confirm against Table S1 before using.
- **Predicted ratio** printed as "vs 2.7^7 = 1244" in the text. My arithmetic: 2.7^7 = 1046, not 1244 (2.77^7 is about 1250, so the printed 1244 looks like the value for 2.77). Check against the PDF and state which exponent base the authors meant.
- **Delta G arithmetic** is internally consistent: -2.74 + -2.32 = -5.06; 5.06 - 0.74 = 4.32; RT ln(1.16) x 2 = 0.74 at 300 K. No issue found.
- **Ionic radius values** are from ref. 69 (Marcus); the authors' correlation between f and radius (ref. 52) is not reproduced here.
- **Surfactant equilibration:** the authors state the microdroplet surfaces may not be fully equilibrated (p. 8828). This is a caveat the authors place on the measured f.
- **Temperature** of nebulised solutions not stated.
