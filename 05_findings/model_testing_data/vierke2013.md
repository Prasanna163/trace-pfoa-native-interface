# vierke2013: Estimation of the Acid Dissociation Constant of Perfluoroalkyl Carboxylic Acids through an Experimental Investigation of their Water-to-Air Transport

Source: Vierke, Berger, Cousins. Environ. Sci. Technol. 2013, 47, 11032-11039 (PDF in 01_literature/MODEL TESTING/es402691z.pdf). Page numbers are journal pages.

## Conditions

- **Vessel and water:** 20 mL water in a 100 mL rectangular polypropylene vessel (bulk 6.5 x 4.0 x 3.6 cm); water surface area 25 cm2; water depth 0.01 m (p. 11033 and Fig. 1 caption). Vessels kept on their sides, stagnant water (no stirring), capped (p. 11034).
- **Spike:** nominally 20 ng per analyte in 20 mL, so about 1 ug L-1 (p. 11034). Stated to be above environmental background and below the concentration at which self-association occurs (p. 11032, p. 11034). For PFOA this is roughly 2.4 nM (conversion from the 414 g mol-1 molar mass printed in the Fig. 1 caption).
- **pH:** adjusted with sulfuric acid; measured with a pH meter (+/- 0.2 units). Targeted pH values: 7.0, 4.5, 3.5, 3.0, 2.5, 1.5, 0.5, 0.0 (p. 11034). Actual pH values in the text: 6.9, 5.0, 3.6, 3.1, 1.6 and 0.6 (p. 11035-11036). Abstract gives a range of pH 0.3 to 6.9. The full list (Table S4) is in the Supporting Information, not in the files. pH stayed constant over four days (p. 11035).
- **Duration:** 2 days chosen for the main experiment (p. 11034). Kinetics checked over 14 days in a pilot (Fig. S1, SI): sorption to walls above the water increased up to about 4 days.
- **Temperature:** the experimental temperature is not stated. 20 C is the temperature of the D_AW,eff value used as model input (p. 11036).
- **Ionic strength / salts:** no salts added; pH set with sulfuric acid. Ionic strength not reported.
- **Quenching and extraction (p. 11034):** water decanted, spiked with internal standard, made to pH > 10 with NaOH to stop further sorption or volatilisation, then diluted with 20 mL methanol. Vessel walls above and below water were cut and rinsed with NaOH in methanol (2.5 mol L-1).
- **Analysis (p. 11034-11035):** UPLC-MS/MS (Acquity, Xevo TQ-S), BEH C18 column, 65 C. Method quantification limits 0.09 ug L-1 (0.4 for PFBA, 0.1 for PFHxA, 0.3 for 8:2 FTUCA).
- **Compounds:** PFBA, PFHxA, PFHpA, PFOA, PFNA, PFDA, PFUnDA, PFDoDA (PFDoDA not detected in water at t0, excluded); PFBS, PFHxS, PFOS (PFSAs); 8:2 FTUCA (semi-quantitative, reference only).

## Data tables

No numeric data table in the main text. Figures 3 and 4 give the experimental data; Tables S5-S8 (SI) give all concentrations and are not in the files. Key numeric results:

| Quantity | Value | Basis | Source |
|---|---|---|---|
| pKa, PFOA (model fit) | 0.5 | Least-squares fit of volatilisation model to % sorbed to top walls; k_A = 0.12 m h-1 | p. 11036 text |
| Upper limit pKa, C4-C11 PFCAs | <= 1.6 (abstract: "< 1.6") | No top-wall sorption at pH 6.9, 5.0, 3.6; threshold placed about 2 pH units below first observed volatilisation, with a conservative limit set at 1.6 | p. 11036 text; abstract |
| pKa, PFSAs | < 0.3 (abstract) | No PFSA volatilisation at the lowest pH | abstract p. 11032 |
| pKa of PFBA / PFHxA (comparison) | consistent with the <= 1.6 upper limit | Compared with literature (ref. 36) | p. 11037 text |
| k_A (fit, air-side) | 0.12 m h-1 | Least-squares fit | p. 11036 text |
| D_AW,eff, PFO(A) | 1.02 x 10^-3 (pH 0.6, 20 C) | Input to model (from ref. 18) | p. 11036 text |
| K_AW,neutral input | Henry's law constant 2.48 Pa m3 mol-1 | Fig. 1 caption (ref. 18) | p. 11033 Fig. 1 caption |
| k_W (example) | 0.001 m h-1 | Fig. 1 caption, illustrative | p. 11033 Fig. 1 caption |
| Molar mass PFOA | 414 g mol-1 | Fig. 1 caption | p. 11033 Fig. 1 caption |
| Protonated fraction at pH 7.0, pKa 0.5 | 3 x 10^-5 % | Derived by authors | p. 11037 text |
| Protonated fraction at pH 7.0, pKa 1.6 | 4 x 10^-4 % | same | p. 11037 text |
| Protonated fraction at pH 5.0, pKa 0.5 | 0.003 % | same | p. 11037 text |
| Protonated fraction at pH 5.0, pKa 1.6 | 0.04 % | same | p. 11037 text |
| Missing mass balance, PFCAs at low pH | 30-40 % | Attributed to wall sorption (not recovered by NaOH-methanol rinse) | p. 11035 text |
| Top-wall sorption, PFCAs | none above MQL at pH >= 3.6 | Experimental | p. 11035 text |

## Fitted parameters reported by the authors

- **pKa(PFOA) = 0.5**, from least-squares fit of Eq. 1-3 to the % sorbed to top walls (p. 11036). Fit sensitivity: k_A is the more sensitive parameter because volatilisation is air-side controlled (p. 11036).
- **k_A = 0.12 m h-1** (fit). The authors say this is about 100 times below typical lake values, consistent with the stagnant set-up (p. 11036).
- **k_W:** the text says "Assuming that 100 k_A is k_w". The preceding sentence says k_A is typically about 100 times larger than k_W, so the intended relation is k_W = k_A / 100. The text is ambiguous as printed.
- **Model equations** (p. 11033-11034):
  - Eq. 1: D_AW = K_AW,neutral / (1 + 10^(pH - pKa)). The anion is assumed not to partition to air.
  - Eq. 2: C_Wt / C_W0 = exp( -k_OW t / Y ), where Y is water depth (m), t time (h), k_OW overall water-to-air mass transfer coefficient (m h-1).
  - Eq. 3: 1 / k_OW = 1 / k_W + 1 / (k_A D_AW). The original model used K_AW instead of D_AW.
- **Turning-point rule** (p. 11033): the pH at the midpoint of the modelled loss curve equals the pKa. The curve levels off about 2 pH units either side of that point (above 99 % neutral acid on the low-pH side, above 99 % anion on the high-pH side). Volatilisation should not occur at water pH more than 2 units above pKa.
- **Upper-limit rule** (p. 11036): pKa upper limit = (lowest pH with no top-wall sorption) - 2 units, applied conservatively.

## pH / salt effects (numbers only)

- **pH:** top-wall sorption (volatilisation proxy) detected at low pH only. No PFCA above MQL on top walls at pH 6.9, 5.0, 3.6 (p. 11035). PFNA and PFDA detected on top walls at pH 3.1 (p. 11036). Others found only below pH ~3 (text).
- **PFSAs:** no PFSA detected on top walls at any pH tested, including the lowest (p. 11035). PFSA mass balances close at all pH (p. 11035).
- **Salt / ionic strength:** none varied.
- **Stirring:** avoided; the authors say aerosol formation was not expected in these vessels (p. 11037).
- **Comparison** (p. 11037): Kaiser et al. reported PFOA transfer from stirred water at pH 7.0 and 5.6; the authors attribute this to aerosol-mediated transfer.

## Figure-only data (approximate)

- **Fig. 3** (p. 11035): % of total amount at t2 remaining in water, top walls and bottom walls, for selected pH (0.3, 2.6, 6.9). Read from Fig. 3, approx. The water fraction (blue bars) is roughly:
  - pH 0.3: PFBA about 85 %; PFHxA about 65 %; PFHpA about 35 %; PFOA about 30 %; PFNA about 30 %; PFDA about 30 %; PFUnDA about 45 %; PFBS about 100 %; PFHxS about 100 %; PFOS about 130 % (includes bottom-wall sorption).
  - pH 2.6 and 6.9: PFCA water fractions roughly 60-100 %; PFSAs about 100 %. Low confidence.
  - Total recovery is below 100 % for PFCAs at pH 0.3 (text: 30-40 % missing).
- **Fig. 4** (p. 11036): % of total amount at t2 sorbed to top walls vs pH. Two panels. Read from Fig. 4, approx. (plus or minus 5 percentage points; pH positions also approximate):
  - Short-chain panel: PFBA about 4 % at the lowest pH, about 0-1 % at higher pH. PFHxA about 24 % at the lowest pH, about 6 % at the next pH (about 0.6), about 1 % near pH 1.6. PFHpA about 45 % at the lowest pH, about 15 % near pH 0.6-0.7, about 2-3 % near pH 1.6.
  - Long-chain panel: at the lowest pH (about 0.3-0.6): PFOA about 49 %; PFNA about 42 %; PFDA about 33 %; PFUnDA about 27 %. Near pH 1.5-1.6: PFOA about 6 %; PFNA about 10 %; PFDA about 22 %; PFUnDA about 14 %. Near pH 2.5 and above: 2 % or less. Zero above pH 3.6, as text states.
- **Fig. 1** (p. 11033): modelled % loss of PFOA after 2 days vs pH for pKa 0 and 3.8. Model outputs, not data.
- **Fig. 2** (p. 11034): vessel diagram. Not data.

## Not available / garbled

- **Supporting Information** (Tables S1-S8, Figs. S1-S4; Table S4 gives the actual pH per vessel) is not in the files. All per-sample concentrations and the pH list are in the SI.
- **Experimental temperature** not stated in main text. The only temperature given (20 C) is for the D_AW,eff input from ref. 18.
- **Eq. 3** is garbled in the text layer. Transcribed above as 1/k_OW = 1/k_W + 1/(k_A D_AW), consistent with the description on p. 11034 (k_W, k_A, D_AW).
- **k_W relation** on p. 11036 is ambiguous as printed (see Fitted parameters).
- **Mass balance** for PFCAs at low pH is negative (30-40 % missing). Authors attribute it to wall sorption; they say methyl-ester formation is ruled out. The fraction of PFCA in the gas phase is not quantified separately.
- **Methanol:** standards were prepared in methanol then blown down; the authors state all methanol was removed and that esterification is not expected (p. 11034, 11035). Residual methanol is not measured.
- **Literature pKa values** quoted in the paper (for example, PFBA 0.2, PFBA-PFHxA 0.31-0.85, PFDA 2.58, PFUnDA 2.61, PFOA <1.0 to 3.8, 1.3, 2.8, 3.8) are cited data from other papers and are not the authors' results.
- **Figure-only values** above are read by eye and carry the stated uncertainty. The pH positions of individual points in Fig. 4 are not individually labelled in the figure, so the pH assignments are approximate.
