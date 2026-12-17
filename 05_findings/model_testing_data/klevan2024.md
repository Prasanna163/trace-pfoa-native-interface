# klevan2024: Accurate Determination of Perfluorooctanoate Aqueous Solubility, Critical Micelle Concentration, and Acid Dissociation Constant

Source: Klevan, Caines, Gomes, Pennell. Environ. Sci. Technol. Lett. 2024, 11, 1398-1405 (PDF in 01_literature/MODEL TESTING/ez4c00858.pdf). Page numbers are journal pages.

## Conditions

- **Compounds:** perfluorooctanoic acid, HPFO (CAS 335-67-1, Sigma-Aldrich) and ammonium perfluoro-n-octanoate, APFO (CAS 3825-26-1, Synquest). Purity confirmed by LC-MS/MS (p. 1400).
- **Matrices:** Milli-Q deionised water (both compounds); 100 mM NaCl (HPFO); 100 mM NH4Cl (APFO) (p. 1398, p. 1400).
- **Preparation:** compound mass added to the matrix; shaken at least 7 days; maximum dissolution reached within 24 h (SI, Section V) (p. 1400).
- **Concentration:** measured by LC-MS/MS of diluted samples, n = 9 replicates (Fig. 1-3 captions, p. 1399-1401). The "target" concentration is mass added / volume; "measured" is LC-MS/MS.
- **Surface tension:** n = 5 replicates per point. Background surface tension: DI water 71.90 mN m-1; 100 mM NaCl 72.19 mN m-1; 100 mM NH4Cl 71.45 mN m-1 (p. 1400, p. 1401 captions).
- **pH:** probe measurement (p. 1402, Fig. 4). pKa from pH and LC-MS/MS data by charge and mass balances, with activity calculations (SI).
- **Temperature:** not stated in the main text (SI).
- **Ionic strength:** no electrolyte added in DI water; 100 mM NaCl (HPFO) or 100 mM NH4Cl (APFO). The paper does not report the ionic strength of the DI-water samples beyond that.
- **Molar values:** given in the text as approximations (for example "~10.86 mM" for 4518 mg/L). The molar mass used is not stated. At 414.07 g mol-1, 4518 mg/L is about 10.91 mM, so the paper's figure implies a slightly different molar mass. Use the mg/L values.

## Data tables

**Table K1: Aqueous solubility, CMC and pKa or Ksp (text values, p. 1399-1403).**

| Compound | Matrix | Solubility (mg/L) | Solubility (mM, text) | CMC (mg/L) | CMC (mM, text) | pKa | Ksp (M2) | Source |
|---|---|---|---|---|---|---|---|---|
| HPFO | DI water | 4518 +/- 183 | ~10.86 | No CMC: solubility reached before micelle formation (measured-concentration plot shows no inflection) | - | 1.35 +/- 0.28 | - | p. 1399 (Fig. 1 caption), p. 1400, p. 1402 |
| HPFO | 100 mM NaCl | 12,532 +/- 119 | ~30 (solubility inflection) | 3036 +/- 702 | ~7.24 | 1.24 +/- 0.58 | - | p. 1399 caption; p. 1400-1401; p. 1402 |
| APFO | DI water | 47,359 +/- 2062 | ~108 | 12,695 +/- 790 | ~25 (target-concentration inflection) | not determined (Ksp used) | 0.0031 +/- 7.0 x 10^-8 | p. 1399; p. 1401; p. 1403 |
| APFO | 100 mM NH4Cl | 44,635 +/- 784 | ~104 | 4934 +/- 537 | ~11.3 | not determined (Ksp used) | 0.0028 +/- 9.2 x 10^-8 | p. 1399; p. 1401; p. 1403 |

Notes on Table K1:
- HPFO DI CMC: the target-concentration plot has an inflection at 4518 mg/L (about 10.86 mM), reported in the literature as CMC. The paper argues this is the solubility limit, not a CMC (p. 1400-1401).
- The solubility and CMC values for 100 mM NaCl are the paper's own; the solubility is 2.8 times DI water (12,532 / 4518, my arithmetic).

**Table K2: pH vs LC-MS/MS concentration, first points (text).**

| Compound | Matrix | Concentration (mg/L) | pH | Source |
|---|---|---|---|---|
| HPFO | DI water | about 48 | 3.73 | p. 1403 text |
| APFO | DI water | about 46 | 5.58 | p. 1403 text |

The paper says hydrogen-ion concentration is more than 70 times higher for HPFO than APFO at the same concentration (p. 1403).

**Table K3: Surface tension at the CMC inflection (text).**

| Matrix | STmin (mN m-1) | Source |
|---|---|---|
| HPFO, DI water | ~17 | p. 1400 text |
| APFO, DI water | ~18.5 | p. 1401 text |
| HPFO, 100 mM NaCl | (see Fig. 2 approx.; no value in text) | p. 1400 Fig. 2 |
| APFO, 100 mM NH4Cl | (see Fig. 3 approx.; no value in text) | p. 1401 Fig. 3 |

## Fitted parameters reported by the authors

- **pKa(HPFO, DI water) = 1.35 +/- 0.28** (p. 1402).
- **pKa(HPFO, 100 mM NaCl) = 1.24 +/- 0.58** (p. 1402). Lower pKa with NaCl: stated as higher dissociation, consistent with higher solubility in NaCl (p. 1402).
- **Ksp(APFO, DI water) = 0.0031 +/- 7.0 x 10^-8 M2** (p. 1403).
- **Ksp(APFO, 100 mM NH4Cl) = 0.0028 +/- 9.2 x 10^-8 M2** (p. 1403).
- **Solubility and CMC inflection values** are the fitted values in Table K1 (inflection-point analysis, not a model fit).
- **Equations:** the main text gives no pKa or Ksp equations; the SI contains the charge-balance, mass-balance and activity equations (p. 1402-1403). Not in the files.

## pH / salt effects (numbers only)

- **pKa:** HPFO 1.35 +/- 0.28 (DI) vs 1.24 +/- 0.58 (100 mM NaCl). The two overlap within the stated uncertainties.
- **HPFO solubility:** 4518 mg/L (DI) to 12,532 mg/L (100 mM NaCl), 2.8 x increase.
- **HPFO CMC:** no CMC in DI water; 3036 +/- 702 mg/L in 100 mM NaCl.
- **APFO CMC:** 12,695 +/- 790 mg/L (DI) to 4934 +/- 537 mg/L (100 mM NH4Cl), a decrease with electrolyte.
- **APFO solubility:** 47,359 +/- 2062 mg/L (DI) to 44,635 +/- 784 mg/L (NH4Cl), a small decrease (common-ion effect, per authors).
- **Counterion and pH at the same concentration (p. 1403):** HPFO at about 48 mg/L is at pH 3.73; APFO at about 46 mg/L is at pH 5.58 (more than 70 times lower hydrogen-ion concentration for APFO).
- **Literature CMC comparison (p. 1400):** about 30 % of literature CMC values lie within 500 mg/L of the measured solubility. Literature APFO CMC of about 10,500 mg/L (fluorescence, no electrolyte) cited (p. 1401).

## Figure-only data (approximate)

- **Fig. 1** (p. 1399): target concentration vs measured concentration for HPFO (DI, NaCl) and APFO (DI, NH4Cl). The plateau (solubility) values are printed in the caption, so no additional data are read from the plot.
- **Fig. 2** (p. 1400): surface tension vs concentration for HPFO. Read from Fig. 2, approx. (plus or minus about 10 %):
  - (a) HPFO in DI, target concentration (mg/L) to surface tension (mN m-1): about 45 to 68; about 100 to 64; about 200 to 61; about 450 to 51; about 1000 to 37; about 2000 to 26; about 4000 to 17; about 10,000 to 17; about 20,000 to 17.5; about 40,000 to 17.
  - (b) HPFO in 100 mM NaCl, target concentration: about 45 to 60; about 100 to 53; about 200 to 49; about 400 to 41; about 1000 to 30; about 4000 to 14; about 10,000 to 40,000 to 14 (plateau).
  - (c) HPFO in DI, measured (LC-MS/MS) concentration: about 50 to 68; about 90 to 64; about 200 to 62; about 700 to 51; about 1300 to 38; about 2200 to 26; about 4500-5000 to 17 (cluster at solubility limit, no inflection).
  - (d) HPFO in 100 mM NaCl, measured concentration: about 60 to 60; about 150 to 53; about 170 to 50; about 420 to 42; about 850 to 30; about 3000 to 14; about 12,000 to 14 (inflection at about 3036 mg/L per text).
- **Fig. 3** (p. 1401): surface tension vs concentration for APFO. Read from Fig. 3, approx.:
  - (a) APFO in DI, target concentration: about 45 to 70.5; about 100 to 69; about 200 to 67; about 450 to 63; about 1000 to 55; about 2000 to 47; about 4500 to 35; about 10,000 to 19.5; about 20,000 to 19.5; about 45,000 to 18.5; about 70,000 to 18; about 80,000 to 18.
  - (b) APFO in 100 mM NH4Cl, target: about 45 to 57.5; about 100 to 52; about 200 to 48.5; about 400 to 42; about 1000 to 32; about 2000 to 25; about 4000 to 17.3; about 10,000 to 17; about 20,000 to 16.7; about 40,000 to 16.5; about 70,000 to 16.5.
  - (c) and (d): measured-concentration versions, same shape; not separately tabulated (values read by eye would duplicate (a) and (b)).
- **Fig. 4** (p. 1402): pH (probe) vs measured LC-MS/MS concentration. Read from Fig. 4, approx.:
  - (a) Milli-Q water. HPFO (circles): about 48 mg/L at pH 3.75; about 90 at 3.5; about 200 at 3.2; about 650 at 2.75; about 2800 at 2.1; about 4500 at 2.0. APFO (squares): about 46 mg/L at pH 5.58; about 90 at 5.55; about 200 at 5.5; about 400 at 5.4; about 2000 at 5.2; about 2800 at 4.9; about 4500 at 4.5; about 12,000 at 3.95.
  - (b) 100 mM NaCl (HPFO) and NH4Cl (APFO). Low confidence, because the two series overlap. HPFO (circles): about 150 mg/L at pH 3.4; about 200 at 3.3; about 450 at 2.9; about 2500 at 2.0; about 12,000 at 1.6. APFO (squares): about 50 mg/L at pH 5.2; about 100 at 5.15; about 200 at 5.1; about 500 at 5.05; about 2000 at 5.0; about 4500 at 4.6; about 12,000 at 4.45. A few additional APFO points near pH 3.9 (about 50 mg/L), 2.5 (about 800) and 1.8 (about 12,000) are visible; assignment to series is uncertain.
  - Each point carries horizontal (concentration) error bars of 1 SD (n = 9). Points at the solubility plateau cluster at the end of each curve.

## Not available / garbled

- **Supporting Information** (SI Sections II, V; pKa and Ksp equations; pH probe calibration; dissolution rate data; literature statistical summary) is not in the files. The pKa method rests on the SI.
- **Temperature** of all measurements is not stated in the main text.
- **Ksp uncertainties** are printed as 7.0 x 10^-8 M2 and 9.2 x 10^-8 M2. Relative to the Ksp values (0.0031 and 0.0028 M2), these are about 0.002 % and 0.003 %, far smaller than the 4.4 % and 1.8 % relative uncertainty on the solubilities that feed them. The printed uncertainties look too small; check against the SI before using them.
- **APFO pKa** is not determined. The paper uses Ksp instead, because ammonium participates in acid-base chemistry (p. 1402-1403).
- **Molar values** in the text use a molar mass not stated in the main text (see Conditions). Use mg/L as printed.
- **Fig. 2 and Fig. 3 plateau values** (about 14 to 18 mN m-1) are read from the plots; the text gives STmin for HPFO DI (about 17) and APFO DI (about 18.5) only.
- **Fig. 4 series assignment** in panel (b) is not clear from the figure. Treat values from panel (b) as approximate.
- **Text inconsistency on CMC framing:** the text says reported literature CMC values "may actually correspond to the solubility limit" and gives about 30 % within 500 mg/L of solubility (p. 1400). This is the paper's comparison, not a new measurement.
- **Counterion dependence:** the paper's pKa and CMC data cover two counterions (H+ and NH4+) and two matrices. Values are not transferable across counterions without the paper's caveats (p. 1403-1404).
