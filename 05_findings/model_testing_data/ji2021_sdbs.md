# ji2021_sdbs: Impact of a Hydrocarbon Surfactant on the Retention and Transport of Perfluorooctanoic Acid in Saturated and Unsaturated Porous Media

Source: Ji Y., Yan N., Brusseau M.L., Guo B., Zheng X., Dai M., Liu H., Li X., Environmental Science & Technology 55 (2021) 10480-10490. Main text only; SI not available. Page references are to the text-layer PAGE tags (journal pages 10480-10490). Table 1 values were checked against the rendered PDF page because the text layer garbles the table.

## Conditions

- PFAS: PFOA, input concentration 10 ug/L for all column experiments (p.2 l.147-151).
- Co-surfactant: SDS (sodium dodecyl sulfate), used at 1, 10 and 100 ug/L (fixed SDS columns) and at constant PFOA:SDS ratios 10:1, 1:1, 1:10 (surface tension) (p.2 l.152-158; p.4 l.333-335).
- Background electrolyte: 0.01 M NaCl for all solutions (p.2 l.175-176; p.3 l.203-204).
- Porous medium: 40/50 mesh natural quartz sand, mean diameter 0.35 mm; TOC 0.04%; Fe+Mn 227 ug/g; washed, dried at 60 C (p.2 l.167-174).
- Column: 15 cm long, 2.5 cm inner diameter, acrylic; dry-packed; bulk density 1.56 +/- 0.006 g/cm3; porosity 0.476 +/- 0.008; saturated and unsaturated, vertical; duplicates (p.2 l.191-199).
- Column flow rate: not stated in main text (SI).
- Water saturation (unsaturated columns): 0.65 (PFOA alone), 0.67 (SDS 1 and SDS 10), 0.68 (SDS 100) (Table 1, PDF-verified).
- Temperature: surface-tension measurements at room temperature (~23 C) (p.2 l.183-184). Column temperature not stated.
- pH: not reported.
- Surface tension: De Nouy ring tensiometer (BZY-4B); calibrated with known mass; at least three stable readings (p.2 l.177-184).
- Retardation: moment analysis of breakthrough curves, not model calibration (p.3 l.219-222).
- Nonreactive tracer: pentafluorobenzoic acid; dispersivity 0.12 cm (saturated), 0.42 cm (unsaturated) from model calibration (p.5 l.471-483).
- Model: 1-D variably saturated flow and transport with nonlinear rate-limited sorption and air-water adsorption, surfactant-induced flow, and multicomponent Langmuir competitive adsorption (p.3 l.248-256).
- Multicomponent Langmuir equation (Eq 1; garbled in text layer; reconstructed; see Not available):
  K_ia,i = (gamma0 b_i / (R T)) (1/a_i) / (1 + sum_{j=1}^{m} C_j / a_j)
  Same form as Eq 1 of the companion Huang et al. 2022 file. a_i and b_i are Szyszkowski parameters of component i (p.3 l.257-282).
- Szyszkowski equation: fitted to all surface-tension data sets; excellent fits (p.4 l.298-301). Parameters in SI Table S1 (not available). Cited combined PFOA data set (Brusseau, ref. 46 in this paper): a = 71.4, b = 0.20 (p.3 l.304-308). Units of a and b not stated in main text.

## K_i values

| PFAS | K_i (with units) | Electrolyte | pH | Conc. | Method | Source location |
|---|---|---|---|---|---|---|
| PFOA (no SDS) | 0.0032 cm (ST, constant-ratio data; PFOA-only curve) | 0.01 M NaCl | not reported | 10 ug/L (target) | Surface tension (Szyszkowski + Gibbs) | p.4 l.349-356; Table 1 |
| PFOA (no SDS) | 0.0036 cm (K_ia from BTC) | 0.01 M NaCl | not reported | 10 ug/L | Column breakthrough, moment analysis | p.7 l.586-591; Table 1 |
| PFOA + SDS 1 ug/L (10:1) | 0.0030 cm (ST) | 0.01 M NaCl | not reported | 10 ug/L PFOA | Surface tension | Table 1; p.4 l.443-445 |
| PFOA + SDS 1 ug/L (10:1) | 0.0036 cm (BTC) | 0.01 M NaCl | not reported | 10 ug/L PFOA | Column breakthrough | Table 1; p.7 l.599-601 |
| PFOA + SDS 10 ug/L (1:1) | 0.0046 cm (ST) | 0.01 M NaCl | not reported | 10 ug/L PFOA | Surface tension | Table 1; p.4 l.445-446 |
| PFOA + SDS 10 ug/L (1:1) | 0.0046 cm (BTC) | 0.01 M NaCl | not reported | 10 ug/L PFOA | Column breakthrough | Table 1; p.7 l.603-604 |
| PFOA + SDS 100 ug/L (1:10) | 0.0319 cm (ST) | 0.01 M NaCl | not reported | 10 ug/L PFOA | Surface tension | Table 1; p.4 l.446-448 |
| PFOA + SDS 100 ug/L (1:10) | 0.0086 cm (BTC) | 0.01 M NaCl | not reported | 10 ug/L PFOA | Column breakthrough | Table 1; p.7 l.603-604 |
| SDS (alone) | 0.002 cm | 0.01 M NaCl | not reported | Not stated in text (presumed 10 ug/L target, unconfirmed) | Surface tension | p.4 l.363-364 |
| PFOA (reference, Brusseau ref. 46 compiled ST data, 10 sets) | 0.0032 cm (0.0024-0.0040, 95% CI) | 0.01 M NaCl | not reported | 10 ug/L | Surface tension (compiled) | p.4 l.357-361 |
| PFOA (reference, Brusseau compiled column data, 7 tests) | 0.0033 cm (0.0028-0.0038, 95% CI) | 0.01 M NaCl | not reported | 10 ug/L | Column (compiled) | p.7 l.593-596 |

Notes on the ST values: the 1:10 value (0.0319) is the ST curve for the constant-ratio data using PFOA concentration; the authors note the SDS = 100 ug/L column K_ia (0.0086) is smaller than the ST value and the predicted R (9.08) is much larger than the measured R (3.59) (p.7 l.624-627; p.8 l.642-644).

## Surface tension data and fitted parameters

- Surface tensions for PFOA, SDS and mixed PFOA-SDS in 0.01 M NaCl: Fig. 1 (figure-only, not extracted) for constant ratios (10:1, 1:1, 1:10), plotted vs PFOA concentration; and Fig. 2 (figure-only) vs total surfactant concentration. Curves coincide with PFOA-alone and SDS-alone curves when total concentration is used (p.4 l.333-348).
- Surface tension of PFOA with fixed SDS (1, 10, 100 ug/L): essentially identical to PFOA with no SDS (Fig. S1; SI, not available) (p.4 l.346-348).
- Szyszkowski parameters for each data set: SI Table S1 (not available). Combined PFOA reference set: a = 71.4, b = 0.20 (see Conditions).
- Surface tension at 10:1, 1:1 and 1:10 ratios: "minimal", "relatively minor", and "significantly increases" surface activity (p.4 l.325-332). No numeric surface tension points in main text.
- K_ia vs PFOA mole fraction (mixed solutions, Fig. 3, figure-only): values within the bounds of PFOA-alone and SDS-alone values; monotonic change consistent with uniform mixing in the adsorbed layer (p.5 l.449-461). Values not extracted.

## Column data

Table 1 (p.4 l.365-429). Values as printed (PDF-verified). Predicted R is for unsaturated columns only (predicted using ST K_ia). Kd in L/kg (saturated columns).

Saturated columns (water saturation 1):

| PFOA (ug/L) | SDS (ug/L) | Water saturation | Measured R | Kd (L/kg) |
|---|---|---|---|---|
| 10 | - (none) | 1 | 1.17 | 0.052 |
| 10 | 1 | 1 | 1.18 | 0.054 |
| 10 | 10 | 1 | 1.36 | 0.114 |
| 10 | 100 | 1 | 1.35 | 0.114 |

Unsaturated columns:

| PFOA (ug/L) | SDS (ug/L) | Water saturation | Measured R | Predicted R | F_AWIA | K_ia from BTC (cm) | K_ia from ST (cm) |
|---|---|---|---|---|---|---|---|
| 10 | - (none) | 0.65 | 2.39 | 2.31 | 0.81 | 0.0036 | 0.0032 |
| 10 | 1 | 0.67 | 2.41 | 2.44 | 0.71 | 0.0036 | 0.0030 |
| 10 | 10 | 0.67 | 2.92 | 2.92 | 0.67 | 0.0046 | 0.0046 |
| 10 | 100 | 0.68 | 3.59 | 9.08 | 0.79 | 0.0086 | 0.0319 |

Table 1 footnotes (as printed): values are means of replicate experiments (n = 2). Predicted R values use K_ia from the constant-ratio surface-tension data. ST K_ia is for constant PFOA-SDS ratio.

Other column values:
- Saturated retardation factor and Kd: small; K_d roughly doubles at SDS 10 and 100 ug/L (p.6 l.525-529).
- Unsaturated F_AWIA range: 0.67 to 0.81 (text p.7 l.565-568; Table S2 not available).
- Retardation factors of PFOA and SDS (text p.8 l.733-735, as printed): 2.4-6.2 (SDS 1 ug/L), 2.9-5.2 (SDS 10 ug/L), 3.3-4.1 (SDS 100 ug/L).
- Differential transport (text p.8 l.736-740): separation of PFOA from SDS "<50%" for SDS 1 ug/L (greatest) and "<15%" for SDS 100 ug/L (least).
- Model fit: mean R2 0.96; RMSE < 0.1 for all simulations (p.8 l.653-654). Surfactant-induced flow: insignificant (p.8 l.654-656). Nonlinear vs linear air-water adsorption: essentially identical (p.8 l.659-661).
- Predicted vs measured for SDS 100 ug/L: the ST-based K_ia gives much larger predicted R (9.08) than measured (3.59); a scaled ST function was needed to fit (p.8 l.699-704; p.9 l.777-779).
- Saturated and unsaturated breakthrough curves: Figs 5-7 (figure-only).

## Salt / pH / co-surfactant effects (numbers only)

- Salt: single condition, 0.01 M NaCl. No salt variation in this paper.
- pH: not reported.
- SDS effect on K_ia (ST, PFOA 10 ug/L; from Table 1):
  - No SDS: 0.0032; SDS 1 ug/L (10:1): 0.0030; SDS 10 ug/L (1:1): 0.0046; SDS 100 ug/L (1:10): 0.0319 cm.
- SDS effect on K_ia (BTC, PFOA 10 ug/L):
  - No SDS: 0.0036; SDS 1: 0.0036; SDS 10: 0.0046; SDS 100: 0.0086 cm.
  - Ratio to PFOA-alone (computed from printed values; text reports +27% and +139%): 1.00, 1.28, 2.39 for SDS 1, 10 and 100 respectively.
- SDS effect on Kd (saturated, L/kg): 0.052 (no SDS), 0.054 (SDS 1), 0.114 (SDS 10), 0.114 (SDS 100). Ratio ~2.2 at SDS 10 and 100 (computed).
- SDS effect on retardation (unsaturated measured R): 2.39 (no SDS), 2.41, 2.92, 3.59.
- SDS effect on F_AWIA: 0.81, 0.71, 0.67, 0.79 (no SDS, 1, 10, 100). Non-monotonic, as printed.
- Model R vs measured for SDS 100: predicted 9.08 vs measured 3.59.

## Not available / in SI / garbled

- SI not available: Table S1 (Szyszkowski parameters for each surface-tension set), Table S2 (F_AWIA), Fig. S1 (surface tensions for PFOA with fixed SDS), Fig. S2 (predicted PFOA and SDS breakthrough curves), method details (column flow rates, model inputs, LC-MS/MS).
- Fig. 1 and Fig. 2 (surface-tension points): figure-only, not extracted.
- Fig. 3 (K_ia vs PFOA mole fraction): figure-only, not extracted.
- Figs 4-7 (breakthrough curves): figure-only, not extracted.
- Eq 1 is garbled in the text layer (p.3 l.257-278); reconstructed. The PDF rendering of page 3 was not checked.
- Table 1 is garbled in the text layer; values above were taken from the rendered PDF page 4 (PDF-verified).
- Kd units L/kg (Table 1) vs cm3/g in the Huang and Yan papers; no conversion applied.
- SDS alone K_ia (0.002 cm, p.4 l.364) is not given with its concentration in the text.
- Column flow rate, pulse size and PFOA/SDS input concentrations for each column are only partly stated; the input PFOA is 10 ug/L throughout (p.2 l.149).
- Temperature for columns and pH: not reported.
