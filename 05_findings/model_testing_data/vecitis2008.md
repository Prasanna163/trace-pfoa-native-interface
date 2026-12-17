# vecitis2008: Enhancement of Perfluorooctanoate and Perfluorooctanesulfonate Activity at Acoustic Cavitation Bubble Interfaces

Source: Vecitis, Park, Cheng, Mader, Hoffmann. J. Phys. Chem. C 2008, 112, 16850-16857 (PDF in 01_literature/MODEL TESTING/jp804050p.pdf). Page numbers below are journal pages.

## Conditions

- **Sonolysis (kinetics):** 358 kHz in Methods (p. 16851) but 354 kHz in Results and Table 2 (p. 16852, p. 16854). Applied power density 250 W L-1; intensity I = 6.4 W cm-2 (p. 16852). 75 % of power transferred to solution by calorimetry (p. 16851). Calorimetric power 120 W over transducer area 23.5 cm2 (p. 16855, in Rmax discussion).
- **Temperature:** 10 C, water-jacketed 600 mL reactor (p. 16851).
- **Gas:** continuously sparged with argon for 30 min before and during reaction (p. 16851).
- **Solution:** distilled/deionised water; PFOA as ammonium salt, PFOS as sodium salt (3M). PFOS and PFOA sonicated together. Initial range 20 nM to 200 uM; higher concentrations not tested because of precipitation (p. 16851). pH, buffer and ionic strength of the sonolysis solutions are not reported.
- **Analysis:** HPLC-MS, PFOS m/z 499, PFOA as decarboxylated m/z 369 (p. 16851).
- **Surface tension:** De Nouy ring (ASTM D1331-89), three replicates per sample, deviation < 1 %. PFOS measured to about 1 mM, where the sodium salt becomes insoluble. Temperature for tensiometry not stated (p. 16851).
- **Kinetic regime (text):** pseudo-first-order at low concentration, zero-order at high concentration (p. 16852). Text gives "[PFOS]i < 25 uM and [PFOS]i < 13 uM" for the exponential fit (p. 16854), which is ambiguous as printed.
- **Equilibrium surface tension:** pure-water gamma0 = 0.072 N m-1 (p. 16853). Fit to Szyszkowski equation in Matlab (p. 16851, p. 16853).

## Data tables

### Table 1: Concentration-dependent sonochemical kinetics (p. 16852, Table 1)

Column headers are as printed. The rate columns are labelled "M min-1" in the paper, but the values match nM min-1 (for example, 0.044 min-1 x 20 nM = 0.88). See Not available / garbled.

**PFOA**

| [PFOA] (nM) | first-order k_app (min-1) | zero-order (as printed) | -d[PFOA]/dt (as printed) |
|---|---|---|---|
| 20 | 0.044 +/- 0.013 | - | 0.88 |
| 200 | 0.047 +/- 0.002 | - | 9.5 |
| 2000 | 0.047 +/- 0.005 | - | 94 |
| 6400 | 0.028 | - | 180 |
| 13100 | 0.026 | 51 | 292 |
| 16500 | 0.0184 | 39 | 259 |
| 30000 | 0.0088 | 65 | 230 |
| 35500 | - | 161 | 161 |
| 42500 | - | 156 | 156 |
| 105000 | - | 273 | 273 |
| 145000 | - | 314 | 314 |
| 221000 | - | 1022 | 1022 |

**PFOS**

| [PFOS] (nM) | first-order k_app (min-1) | zero-order (as printed) | -d[PFOS]/dt (as printed) |
|---|---|---|---|
| 20 | 0.025 +/- 0.005 | - | 0.5 |
| 200 | 0.028 +/- 0.006 | - | 5.5 |
| 2000 | 0.028 +/- 0.005 | - | 56 |
| 7300 | 0.023 | - | 165 |
| 14000 | 0.019 | - | 269 |
| 16000 | 0.019 | 10 | 254 |
| 26400 | 0.010 | 56 | 229 |
| 30200 | 0.012 | 69 | 313 |
| 39000 | - | 152 | 152 |
| 67300 | - | 170 | 170 |
| 116000 | - | 250 | 250 |
| 202000 | - | 1150 | 1150 |

### Table 2: Sonochemical vs equilibrium surface activity (p. 16854, Table 2)

Printed values. Entries marked (parsed) had their reference superscript merged into the number in the text layer; the parsed value is given with the raw string.

| System | Frequency (kHz) | Power density (W L-1) | Gamma_eq,max (mol m-2) | K_eq (M-1) | V_sono,max | K_Sono (M-1) | K_Sono/K_Eq | ref |
|---|---|---|---|---|---|---|---|---|
| PFOS | 354 | 250 | 5.1e-6 | 1970 | 230 nM min-1 | 121000 | 60 | this work |
| PFOA | 354 | 250 | 4.5e-6 | 360 | 1660 nM min-1 | 28500 | 80 | this work |
| SDS | 47 | - | 6.9e-6 (raw "6.9e-652"; parsed ref 52) | 400 (parsed; raw "40052") | 1 uM min-1 | 5000 | 12.5 | 31 |
| SOS | 47 | - | 6.4e-6 (raw "6.4e-652"; parsed ref 52) | 22 (parsed; raw "2252"), see Not available | 1.4 uM min-1 | 8000 | 410 | 31 |
| Humic | 20 | 14000 | 4.6e-6 (raw "4.6e-653"; parsed ref 53) | 1180 (parsed; raw "118053") | - | 4e6 | 3400 | 29 |

### Equilibrium surface-excess fit (p. 16853, text; no separate table)

| Quantity | PFOA | PFOS | Source |
|---|---|---|---|
| Gamma_Max,eq (mol m-2) | 4.5e-6 | 5.1e-6 | p. 16853 text |
| K_eq (L mol-1) | 360 | 1970 | p. 16853 text |
| Competitive surface excess under saturation | PFOA reduced 7.2x by PFOS competition (noncompetitive vs competitive curve) | - | p. 16853-16854 text |

## Fitted parameters reported by the authors

- **Langmuir / Szyszkowski equilibrium fit** (p. 16853): Gamma_Max,eq and K_eq as in the table above.
- **Langmuir-Hinshelwood kinetic fit** (abstract p. 16850; Conclusions p. 16856): V_Max-PFOA = 2230 +/- 560 nM min-1; V_Max-PFOS = 230 +/- 60 nM min-1; K_Sono-PFOS = 120 000 M-1 (abstract, Conclusions) or 121 000 M-1 (p. 16855, Table 2); K_Sono-PFOA = 28 500 M-1. Stated as 60x (PFOS) and 80x (PFOA) K_eq (abstract; Table 2; p. 16855).
- **Experimental saturation rate** (p. 16855): V_Max,App-PFOA = 240 +/- 60 nM min-1; V_Max,App-PFOS = 230 +/- 60 nM min-1 (13 uM < [PFOX]i < 150 uM).
- **Low-concentration first-order constants** (p. 16853): k_app-PFOA = 0.047 min-1; k_app-PFOS = 0.028 min-1; ratio k_app-PFOA/k_app-PFOS = 1.68.
- **Theoretical rate ratio** (p. 16855): V_Max,Theo-PFOA / V_Max,Theo-PFOS = 9.3, from K_eq PFOS/K_eq PFOA = 5.5 and k_app ratio 1.68. Used to set V_Max-PFOA = 2230 nM min-1 (p. 16855).
- **Competitive Langmuir fit, PFOS** (Eq. 15, p. 16855): best fit to the data when K_Sono-PFOS = 100 x K_eq-PFOS, with V_Max-PFOS = 230 nM min-1. Fits at K_Sono = K_eq and 10 x K_eq are shown for comparison (Fig. 4).
- **Competitive Langmuir fit, PFOA** (Eq. 16, p. 16855): with V_Max-PFOA = 240 nM min-1 no set of K_Sono values gives a good fit; with V_Max-PFOA = 2230 nM min-1 the best qualitative fit is K_Sono-PFOA = 100 x K_eq-PFOA (Fig. 5b). The paper also reports a good fit with 1000 x K_eq at 240 nM min-1 (p. 16855; Fig. S3 in SI).

### Equations as printed (text extraction, checked against PDF pp. 16853-16855)

- Eq. 1: d[PFOX]/dt = -k_app-PFOX [PFOX]
- Eq. 2: d[PFOX]/dt = -k_app-PFOX'
- Eq. 3 (equilibrium Langmuir): Gamma_ex,eq^PFOX = Gamma_Max,eq^PFOX * K_eq^PFOX [PFOX] / (1 + K_eq^PFOX [PFOX])
- Eq. 4 (Szyszkowski): Pi = gamma0 - gamma[PFOX] = n R T Gamma_Max,eq^PFOX ln(1 + K_eq^PFOX [PFOX]). The symbol n is not defined in the text.
- Eq. 5 (competitive, PFOA): Gamma_ex,eq^PFOA = Gamma_Max,eq^PFOA * K_eq^PFOA [PFOA] / (1 + K_eq^PFOA [PFOA] + K_eq^PFOS [PFOS])
- Eq. 6: theta_Sono^PFOX = K_Sono^PFOX [PFOX] / (1 + K_Sono^PFOX [PFOX])
- Eq. 7: d[PFOX]/dt = -V_Max^PFOX theta_Sono^PFOX
- Eq. 11 (low concentration): k_app-PFOX = -V_Max^PFOX K_Sono^PFOX as printed. The minus sign appears to be the rate sign convention; the physical relation is k_app = V_Max K_Sono.
- Eq. 15 (competitive, PFOS): d[PFOS]/dt = -V_Max^PFOS * K_Sono^PFOS [PFOS] / (1 + K_Sono^PFOS [PFOS] + K_Sono^PFOA [PFOA])
- Eq. 16 (competitive, PFOA): d[PFOA]/dt = -V_Max^PFOA * K_Sono^PFOA [PFOA] / (1 + K_Sono^PFOA [PFOA] + K_Sono^PFOS [PFOS])
- Eq. 17 (bubble R_max) is a bubble-dynamics calculation, not a fit. Text is garbled. Not transcribed.

## pH / salt effects (numbers only)

- **pH:** not varied, and no pH value reported for the sonolysis experiments.
- **Salt / ionic strength:** no salt added in the kinetic runs (none stated). No numbers.
- **Competition:** PFOS outcompetes PFOA for surface sites. PFOA surface excess under saturation is reduced 7.2x in the competitive curve (p. 16853-16854).
- **Mixed PFOS + PFOA surface tension:** the mixture curve overlaps the PFOS curve, so PFOS controls surface tension (p. 16853). No numbers.
- **Concentration effect (not salt):** rates rise steeply above about 200 uM (p. 16855, Table 1). Authors attribute this to SDS-like bubble-clustering effects and do not model it.

## Figure-only data (approximate)

- **Fig. 2a** (p. 16852): surface tension vs PFOX (nM, log axis 1e3 to 1e8). Read from Fig. 2a, approx.:
  - PFOS (red): about 74 mN m-1 near 1e3 nM, about 45 mN m-1 near 1e6 nM (data end at about 1-2 mM, as the text states).
  - PFOA (blue): about 73 mN m-1 near 1e5 nM, about 70 near 1e6 nM, about 50 near 1e7 nM, about 24 near 4e7 nM.
  - Approximate, plus or minus 3 mN m-1.
- **Fig. 2b** (p. 16852): surface excess vs concentration (Langmuir curves, noncompetitive and competitive). Plateaus about 5e-6 mol m-2 at high concentration (read from Fig. 2b, approx.), consistent with Table text values.
- **Fig. 3** (p. 16852): absolute degradation rate vs initial concentration. Text states these points are the Table 1 values (p. 16852). Not re-read separately.
- **Fig. 4** (p. 16854): PFOS rate vs [PFOS]i, log-log, with model lines for K_Sono = K_eq, 10 x K_eq, 100 x K_eq. The black points match Table 1. Lines are model outputs, not data.
- **Fig. 5** (p. 16855): PFOA rate vs [PFOA]i with model lines. Caption on p. 16855 labels the panel "PFOS" but plots PFOA (caption error). Points match Table 1.
- **Fig. 6** (p. 16856): illustrative model curves for Gamma_ex vs concentration. Not data.

## Not available / garbled

- **Supporting Information** (Figs. S1-S4, alternative LH fits) is not in the files.
- **Table 1 units:** header reads "M min-1" but values are nM min-1 (checked: 0.044 min-1 x 20 nM = 0.88; 0.047 min-1 x 2000 nM = 94; both match the printed rate column). Used as nM min-1 in the summary above.
- **Table 1 column placement:** the zero-order column and the -d/dt column are both populated for intermediate rows (for example, PFOA 13100 nM: zero-order 51, -d/dt 292). The paper states the overall rate is the time-average of a linear and an exponential fit (p. 16853). The column meaning for these rows is not explicit; reproduced as printed.
- **Table 2 parsing:** the reference superscripts merged into numbers for SDS (raw "40052"), SOS (raw "2252") and humic (raw "118053"). SDS and humic parse cleanly (K_Sono/K_Eq = 5000/400 = 12.5 and 4e6/1180 = 3390, close to the printed 3400). For SOS, a parsed K_eq of 22 gives 8000/22 = 364, not the printed ratio of 410. Either the K_eq parse is wrong or the ratio is. Check against the original table before using SOS.
- **Consistency check, V_Max-PFOA (my arithmetic on printed values):** K_Sono-PFOA = 28 500 M-1 is reproduced by k_app/V_Max = 0.047 min-1 / 1660 nM min-1 (about 2.8e4 M-1). It is not reproduced by 2230 nM min-1 (which gives about 2.1e4 M-1). The PFOS equivalent, 0.028 / 230 nM min-1, reproduces 121 000 M-1. So the PFOA rate ceiling used to derive K_Sono is 1660, not the 2230 in the abstract.
- **Three different PFOA V_Max values in the paper:** 2230 +/- 560 nM min-1 (abstract p. 16850; Conclusions p. 16856; used in Fig. 5b); 1660 nM min-1 (Table 2 "V_sono,max"); 240 +/- 60 nM min-1 (experimental saturation, p. 16855; used in Fig. 5a). The authors explain the 2230 value as theoretical scaling by 9.3 for PFOS competition (p. 16855). Modellers should choose and document which one.
- **K_Sono-PFOS:** 120 000 (abstract, Conclusions) vs 121 000 (p. 16855, Table 2).
- **Gamma_Max ratio:** text says Gamma_Max,PFOA = 1.1 x Gamma_Max,PFOS (p. 16855), but printed values give 4.5e-6 (PFOA) and 5.1e-6 (PFOS), so PFOA/PFOS = 0.88. The text ratio does not match the printed values.
- **Frequency:** 358 kHz (Methods, p. 16851; Fig. 1 caption) vs 354 kHz (Results, p. 16852; Table 2).
- **Temperature for surface tension** not stated; ionic strength and pH of the equilibrium solutions not stated.
- **Units:** K in L mol-1 (equilibrium) and M-1 (sonochemical), same unit. V in nM min-1. Gamma in mol m-2.
- **Eq. 17** (bubble R_max) is garbled in text layer and not needed for the model.
