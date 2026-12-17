# burns2008_with_comment: Experimental pKa Determination for Perfluorooctanoic Acid (PFOA) and the Potential Impact of pKa Concentration Dependence on Laboratory-Measured Partitioning Phenomena and Environmental Modeling

This file holds three papers: the primary paper (Burns et al. 2008, es802047v), the Comment on it (Goss and Arp 2009, es900451s) and the Burns et al. response (2009, es900815a). Part A is the primary paper with the required sections. Part B is the Comment, Part C is the Response, and Part D sets out the dispute point by point with the numbers from each side.

Sources (PDFs in 01_literature/MODEL TESTING/):
- Burns, Ellis, Li, McMurdo, Webster. Environ. Sci. Technol. 2008, 42, 9283-9288 (es802047v).
- Goss, Arp. Comment. Environ. Sci. Technol. 2009, 43, 5150-5151 (es900451s).
- Burns, Ellis, Webster, McMurdo. Response. Environ. Sci. Technol. 2009, 43, 5152-5154 (es900815a).

Page numbers are journal pages.

---

## Part A: Burns et al. 2008 (es802047v)

### Conditions

- **Method:** potentiometric alkalimetric titration in methanol-water mixed solvents, extrapolated to aqueous pKa with the Yasuda-Shedlovsky treatment (p. 9284). Titration of PFOA at five concentrations, 1-5 mM (Fig. 1, Fig. 2). Methanol contents used are described in the response as 10 %, 20 % and 30 % v/v (Part C), and the main text refers to "different aqueous cosolvent compositions" (p. 9284). Methanol contents are not tabulated in the main text.
- **Validation:** acetic acid (0.4 %) and formic acid (0.2 %) in 10 % v/v methanol gave psKa of 3.78 +/- 0.1 and 4.76 +/- 0.1, compared with literature 3.745 and 4.758 (p. 9284).
- **Monomer extrapolation:** aqueous pKa vs [PFOA] extrapolated to infinite dilution (Fig. 2) (p. 9285).
- **Sorption check:** glassware sorption tested by LC/MS/MS against solution volume-to-surface ratio and time; not detected (p. 9285).
- **19F NMR:** titration from 23 samples of increasingly acidified buffer (p. 9285). Concentration of the NMR samples is not stated in the main text. The Comment gives 5 mM (Part B).
- **Diffusion-ordered 19F NMR:** used to confirm aggregation varies with pH (p. 9286).
- **Temperature:** not stated in the main text (details in the Supporting Information, not in the files).
- **Ionic strength:** KCl and KNO3 are listed among the reagents (p. 9283-9284), but no ionic-strength value is given in the main text.
- **Aggregation thresholds cited** (p. 9283-9284): Lopez-Fontan et al. observed initial aggregation at (4.6 +/- 1.4) x 10^-12 mol dm-3 (4.6 pM) and premicellar aggregation at 0.01 mol dm-3. The authors say the monomeric pKa applies below 4.6 pM, about 2 ng L-1.
- **Solubility:** PFOA aqueous solubility estimated at 0.026 mg L-1 (6.3 nM) from EPI Suite (p. 9284).

### Data tables

**Table A1: psKa and aqueous pKa of PFOA (text and fit values; the full psKa table is Table S1 in the Supporting Information, not in the files).**

| Quantity | Value | Concentration / conditions | Source |
|---|---|---|---|
| psKa, 5 mM PFOA (average) | 2.75 +/- 0.02 | Mixed-solvent titration, average over methanol contents | p. 9284 text |
| psKa, Brace (2.80) | 2.80 | Brace 1962, nearly identical titration conditions (cited) | p. 9284 text |
| pKa, monomeric PFOA | 3.8 +/- 0.1 (R^2 = 0.9) | Extrapolated to infinite dilution from Fig. 2 | abstract p. 9283; p. 9285 text |
| pKa at 5 mM from Yasuda-Shedlovsky fit | 3.2 (Figure 2 at 5 mM; quoted by the Response as 3.2 +/- 0.1) | Fig. 2 fit, caption (p. 9285) | p. 9285 Fig. 2; Part C |
| pKa, PFOA, 19F NMR inflection (aggregated, purely aqueous per Part C) | 2.3 | 23 samples, NMR; concentration not stated in main text | p. 9285 text; abstract p. 9283 ("suppressed to ~2.3 at higher concentrations") |
| Validation, acetic acid psKa | 3.78 +/- 0.1 (lit. 3.745) | 0.4 % in 10 % v/v MeOH | p. 9284 text |
| Validation, formic acid psKa | 4.76 +/- 0.1 (lit. 4.758) | 0.2 % in 10 % v/v MeOH | p. 9284 text |
| Literature PFOA pKa range | 1.01 to 2.8 (measured); 0 (predicted) | Review of five measurements | p. 9283 text |

**Table A2: Fig. 2 data (approximate, read from figure; the figure is the only numeric source for these points).**

| [PFOA] (mM) | pKa (approx.) | Error bar (approx.) | Source |
|---|---|---|---|
| 1 | 3.69 | about +/- 0.1 | Fig. 2 (approx.) |
| 2 | 3.68 | about +/- 0.1 | Fig. 2 (approx.) |
| 3 | 3.37 | about +/- 0.1 | Fig. 2 (approx.) |
| 4 | 3.34 | about +/- 0.1 | Fig. 2 (approx.) |
| 5 | 3.21 | about +/- 0.1 | Fig. 2 (approx.) |

### Fitted parameters reported by the authors

- **Concentration-dependence fit (Fig. 2 caption, p. 9285):** pKa = -0.1278 [PFOA] + 3.8437, R^2 = 0.9059. The unit of [PFOA] is not printed in the caption; the titration range is 1-5 mM, so mM is the likely unit (not stated by the authors). Evaluated at 5 mM this gives about 3.2, matching the response figure (Part C).
- **Monomeric pKa:** 3.8 +/- 0.1 at infinite dilution (p. 9285).
- **Henderson-Hasselbalch activity form** (Eq. 2-3, p. 9284):
  - Eq. 2: Ka = [H3O+][A-] gammaH3O+ gammaPFO- / ([HA] gammaHA)
  - Eq. 3: pH = pKa + log([A-]/[HA]) + log(gammaA- / gammaHA)
- **Thermodynamic relation** (Eq. 4-5, p. 9286): Delta G = H - T Delta S; Delta G = 2.3026 R T pKa. Used qualitatively.
- No fitted pKa for the NMR titration is given beyond the inflection value (2.3).

### pH / salt effects (numbers only)

- **pH:** 19F NMR chemical shift and peak intensity of PFO(A) vary with pH, consistent with a fall in monomer relative to premicellar aggregate (p. 9285). Inflection at pKa 2.3. Completely aggregated PFO still seen at pH 1 (p. 9286).
- **Concentration (pKa shift):** pKa 3.8 at infinite dilution, decreasing with concentration. Shifted to about 2.3 by aggregation in the NMR titration (abstract).
- **Cosolvent:** pKa values vary with methanol content, showing curved (non-linear) psKa vs methanol plots (p. 9284). Yasuda-Shedlovsky linearisation used.
- **Salt:** not varied; no numbers.
- **Environmental pH examples** (p. 9285-9287): typical Ontario rainwater (pH about 4.5) gives about 17 % neutral acid at pKa 3.8; at pH 7, about 0.1 % neutral acid at pKa 3.8 (text, p. 9287: "~0.1%"), versus about 0.003 % at pKa 2 (text, other models).

### Figure-only data (approximate)

- **Fig. 1** (p. 9285): Yasuda-Shedlovsky plots, psKa + log[H2O] vs dielectric^-1 (0.0133 to 0.0157) for 1.0, 2.0, 3.0, 4.0 and 5.0 mM PFOA. Read from Fig. 1, approx.:
  - 1.0 mM: about 5.15 at dielectric^-1 0.0133; about 5.10 at 0.0157.
  - 2.0 mM: about 4.85 at 0.0133; about 4.74 at 0.0157.
  - 3.0 mM: about 4.66 at 0.0133; about 4.57 at 0.0157.
  - 4.0 mM: about 4.57 at 0.0133; about 4.45 at 0.0157.
  - 5.0 mM: about 4.44 at 0.0133; about 4.35 at 0.0157.
  - The y-axis quantity is psKa + log[H2O] (as printed), not psKa itself.
- **Fig. 2** (p. 9285): see Table A2.

### Not available / garbled

- **Table S1** (psKa at each concentration and methanol content), **Table S2** (fluorinated and alkanoic acid pKa comparison), **Table S3** (1H NMR shifts), **Figs. S1, S2, S5** (titration, Gran plot, NMR titration) and the 19F DOSY data are in the Supporting Information, not in the files.
- **Units of [PFOA]** in the Fig. 2 fit are not printed.
- **Temperature and ionic strength** of the titrations are not given in the main text.
- **NMR concentration** not stated in the main text.
- **Text errors:** the Note Added says the ASAP version had minor text errors in the Introduction, corrected on 11 November 2008. The version in the files is the corrected one as far as the text shows.
- **Fig. 2 points** in Table A2 are read by eye; the printed fit line is the authoritative form.

---

## Part B: Comment, Goss and Arp 2009 (es900451s)

Title as printed: "Comment on 'Experimental pKa Determination for Perfluorooctanoic Acid (PFOA) and the Potential Impact of pKa Concentration Dependence on Laboratory-Measured Partitioning Phenomena and Envrionmental Modeling'". Environ. Sci. Technol. 2009, 43, 5150-5151. Authors: Kai-Uwe Goss (UFZ Leipzig) and Hans Peter H. Arp (NGI, Oslo).

### Numbers cited in the Comment

- Predicted or measured pKa values cited by the Comment: ACD (version 12.0) predicts pKa 0.5 for linear PFOA. Ellis and Webster's (ref. 2) linear-vs-branched difference of 0.97 is said to rest on the same software (p. 5151).
- COSMOtherm (C2.1, release 01.07) general performance: standard deviation 0.5 log units (ref. 11) (p. 5151).
- Interpolated pKa of 5 mM PFOA from NMR: 2.3 (Burns text and Fig. S5). From Yasuda-Shedlovsky (Fig. 2): 3.2 at 5 mM. The Comment calls this a discrepancy of "nearly 1 order of magnitude" (p. 5151).
- Moroi et al. (ref. 7): pKa for short-chain acids 0.6-0.4 (as read by the Comment, p. 5150-5151); aggregation said to increase pKa (Comment disputes Burns' reading of Moroi as "aggregation decreases pKa").
- Lopez-Fontan et al. (ref. 9): pKa 1.31. Ylinen et al. (ref. 10): pKa 2.5 with no source. Guo et al. (ref. 8): no quantitative pKa.
- Recommended model range: pKa 0 to 4 (Armitage et al. 2009, ref. 12) (p. 5151).

### Specific points in the Comment (summary)

1. Surface hydronium and pH: Burns and Ellis and Webster claim a surface pH difference. The Comment says Vacha and Jungwirth only postulate elevated hydronium concentration, not activity; the Comment cites a personal communication from Jungwirth. Hence there is no basis for elevated surface protonation of PFO (p. 5150).
2. Moroi et al.: the Comment says Moroi et al. report aggregation increases pKa, not decreases it. It also says Moroi's short-chain values imply near-zero pKa for longer chains (p. 5150).
3. Literature support for pKa 3.8: the Comment argues most cited literature does not support 3.8 (Guo, Lopez-Fontan, Ylinen) (p. 5150-5151).
4. Five-millimolar discrepancy: NMR 2.3 vs Fig. 2 3.2 at 5 mM, unexplained (p. 5151).
5. ACD software: ACD gives 0.5 for linear PFOA, and the Comment argues the same software cannot be used to claim a 1-unit difference for branched isomers while rejecting its absolute value (p. 5151).
6. COSMOtherm: the Comment says COSMOtherm performs within general accuracy for fluorinated acids and that the helical conformation is included, so the claim that molecular modelling is "off by more than 3 orders of magnitude" is unlikely (p. 5151).
7. Conclusion: the controversy is unresolved; modellers should use the range 0 to 4 (p. 5151).

---

## Part C: Response, Burns, Ellis, Webster and McMurdo 2009 (es900815a)

Title as printed: "Response to Comment on 'Experimental pKa Determination for Perfluorooctanoic Acid (PFOA) and the Potential Impact of pKa Concentration Dependence on Laboratory-Measured Partitioning Phenomena and Environmental Modeling'". Environ. Sci. Technol. 2009, 43, 5152-5154.

### Numbers cited in the Response

- **Surface pH and transfer kinetics:** k1 approximately 10^10 M-1 s-1; k-1 approximately 10^4.5 M-1 s-1 (Isaacs, ref. 7). Rate = k2 [PFOA(aq)] = (k2 [PFO-] aH3O+ gamma) / Ka (p. 5152).
- **Surface acidity:** Buch et al. and Vacha et al. state the water surface is predicted acidic with pH < 4.8 (p. 5152).
- **COSMOtherm and computed pKa:** Rayne et al. state that computational methods agree with experiment for C2-C5 but underestimate by about 1 pKa unit at C6 and about 3 units at C12 (p. 5153, quoting ref. 14).
- **Literature summary (p. 5152-5153):**
  - Theoretical PFOA pKa: about 0.0 (COSMOtherm, refs. 11, 12), -0.2 (SPARC, ref. 13), -0.1 (semi-empirical QM, ref. 14).
  - Ylinen et al.: pKa 2.5, no experimental detail (ref. 15).
  - Brace (ref. 17): Ka of 0.005 M PFOA in 50 % aqueous ethanol, NaOH titration: pKa 2.80 +/- 0.03; no control of total ionic strength or cosolvent effect.
  - Moroi et al. (ref. 10): C2-C5 pKa 0.5-0.62, 0.42-0.54, 0.32-0.44, 0.43-0.64; C6 0.74-0.92; C10 2.58; C11 2.61; C12 3.13. PFOA interpolated under aggregation: 0.74-2.58.
  - Lopez-Fontan et al. (ref. 16): pKa 1.31 +/- 0.07 for partially aggregated (not micellar) PFO.
  - Igarashi and Yotsuyanagi (ref. 18): 0.015 M PFOA in ethanol-water with 0.1 M NaCl, extrapolated to 0 % ethanol: pKa 1.01.
- **Aggregation:** PFO begins to aggregate at 4.6 x 10^-12 M, with CMC 8-30 mM depending on counterion (ref. 16) (p. 5152).
- **Potentiometric titration at 5 mM:** methanol 10 %, 20 %, 30 % v/v; y-intercept pKa = 3.2 +/- 0.1 (p. 5153). NMR (purely aqueous) pKa approximately 2.3 (p. 5153).

### Points in the Response (summary)

1. Surface pH irrelevant: the true pH of the water surface is said to be irrelevant. PFO always coexists with PFOA, so partitioning occurs at any pH, provided k2 or [PFO-] at the surface is large enough (p. 5152).
2. Moroi et al.: the Response says Moroi et al. state aggregation or micellation of acid anions and that their pKa values for C5-C11 are for oligomeric species. It says Moroi expect pKa to increase with chain length (p. 5153).
3. Literature values: the Response argues all experimental values, once aggregation is considered, are in agreement with 3.8 (p. 5152-5153).
4. Five-millimolar discrepancy: NMR pKa approximately 2.3 in pure water vs potentiometric 3.2 +/- 0.1 at 5 mM with 10-30 % methanol; the aggregation state differs between the two systems, so the values are not expected to match (p. 5153).
5. ACD: the Response says the ACD pKa differences are used only to illustrate the shape of the relation and that systematic error cancels when taking differences (p. 5152).
6. COSMOtherm: the Response says the perfluorinated tail is accounted for but the aqueous behaviour is not. Rayne et al. show computed values underestimate experimental pKa for chains longer than C6 (p. 5153).
7. Recommendation: the Response does not explicitly endorse a 0-4 range. It recommends that models re-examine assumptions when they disagree with multiple experiments (p. 5153).

---

## Part D: What the Comment disputes and what the Response answers

| # | Issue | What the Comment (Goss and Arp) disputes, with numbers | What the Response (Burns et al.) answers, with numbers | Status |
|---|---|---|---|---|
| 1 | Surface pH and mechanism of aerosol-mediated PFOA transfer | Surface hydronium is elevated, not hydronium activity (Jungwirth personal communication); so no surface-enhanced protonation. The proposed mechanism "cannot exist" (p. 5150). | Surface pH is irrelevant; PFO always coexists with PFOA. Rate = k2 [PFOA(aq)] = k2 [PFO-] aH3O+ gamma / Ka, with k1 about 10^10 M-1 s-1 and k-1 about 10^4.5 M-1 s-1. Cites surface pH < 4.8 (Buch, Vacha) (p. 5152). | Not settled; Response relies on a rate expression without a surface-specific measurement in the Response. |
| 2 | Moroi et al. (2001) and aggregation | Moroi reported aggregation increases pKa; short-chain values 0.4-0.6 imply near-zero pKa for longer chains (p. 5150). | Moroi state aggregation is clear (C5-C11 values are oligomeric); Moroi expect pKa to increase with chain length; C6 0.74-0.92, C10 2.58, C11 2.61, C12 3.13; PFOA under aggregation 0.74-2.58 (p. 5152-5153). | Disputed. Both sides quote the same numbers for Moroi. |
| 3 | Other literature cited in favour of 3.8 | Guo et al.: no quantitative pKa. Lopez-Fontan: pKa 1.31 (closer to 0). Ylinen: 2.5 with no source (p. 5150-5151). | Brace 2.80 +/- 0.03 (50 % ethanol, 0.005 M); Lopez-Fontan 1.31 +/- 0.07 (partially aggregated); Igarashi 1.01 (0.015 M, 0.1 M NaCl, ethanol-water extrapolation); all reflect aggregation (p. 5152-5153). | Disputed. The Response treats these as aggregation-affected values. |
| 4 | 5 mM pKa discrepancy | NMR pKa 2.3 vs Fig. 2 fit 3.2 at 5 mM; unexplained, "casts doubt on either pKa value" (p. 5151). | NMR in pure water: pKa approximately 2.3. Potentiometric in 10, 20, 30 % v/v methanol, y-intercept 3.2 +/- 0.1 at 5 mM. Different aggregation states (p. 5153). | Explained by the Response (different media and aggregation state). No further Comment reply is in the files. |
| 5 | ACD software and branched isomers | ACD predicts 0.5 for linear PFOA, over 3 orders of magnitude below the measured 3.8. Ellis and Webster (ref. 2) use ACD for a 0.97 difference for branched vs linear. Inconsistent (p. 5151). | ACD used only for pKa differences, which cancel systematic error. No laboratory pKa for branched PFCAs exists (p. 5152). | Partly accepted: Response concedes the absolute ACD values are not reliable. |
| 6 | COSMOtherm accuracy for PFOA | Standard deviation 0.5 log units; helical conformation included; "very little likelihood" of error more than 3 orders of magnitude (p. 5151). | Rayne et al.: computational methods underestimate pKa for chains beyond C6 by about 1 unit at C6 to about 3 at C12. Computed pKa values for long chains cannot be trusted (p. 5153). | Disputed. The Response cites a different literature assessment for long-chain accuracy. |
| 7 | Modelling recommendation | Use the 0-4 pKa range (Armitage et al.) until resolved (p. 5151). | Re-examine model assumptions where they disagree with several experiments (p. 5153). | Not resolved in the Response. |
| 8 | Aggregation thresholds | Not discussed in the Comment. | PFO aggregation begins at 4.6 x 10^-12 M; CMC 8-30 mM depending on counterion (ref. 16) (p. 5152). | Context added by Response. |

### Summary of the disagreement for modelling

- Burns et al. measured a monomeric-limit pKa of 3.8 +/- 0.1 by extrapolation to infinite dilution (p. 9285). They also measured an aggregated (2.3, NMR) and intermediate (3.2 at 5 mM) pKa.
- The Comment argues the 3.8 value conflicts with theory (about 0 to 0.5) and that the literature it cites points closer to zero (for example Lopez-Fontan 1.31, Ylinen 2.5 unsourced). It also says the surface-pH mechanism is not supported.
- The Response argues the 3.8 value is the monomeric limit, that the literature values are aggregation-affected, and that computed values are unreliable for long-chain PFCAs.
- Neither side provides a new measurement that resolves the issue in these papers. For a model, the paper shows the pKa depends on concentration (aggregation): values from 1 to about 3.8 are reported depending on concentration and medium.

---

## Not available / garbled (all parts)

- Supporting Information for Burns 2008 (Tables S1-S3, Figs. S1-S5, DOSY and NMR details) is not in the files. Table S1 is the one that gives the psKa values behind Fig. 2.
- Units of [PFOA] in the Fig. 2 fit are not printed.
- Temperature and ionic strength are not stated for the titrations.
- The 19F NMR concentration is not stated in the Burns 2008 main text.
- The Comment's Fig. 1 (COSMOtherm 3D structure) is a structure only, not data.
- Reference numbers in each of the three papers refer to that paper's own list, so "ref. 2" in the Comment (Ellis and Webster 2009) and "ref. 3" in the Response (Burns et al. 2008) are not interchangeable with each other.
- The Response does not give the pKa value for branched or long-chain PFCAs; the authors state these are not yet measured (Burns 2008, p. 9286).
