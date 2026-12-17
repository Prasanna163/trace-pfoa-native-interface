# huang2022_multicomponent: The impact of multiple-component PFAS solutions on fluid-fluid interfacial adsorption and transport of PFOS in unsaturated porous media

Source: Huang D., Saleem H., Guo B., Brusseau M.L., Science of the Total Environment 806 (2022) 150595 (short communication). Main text only; SI not available. Page references are to the journal page numbers in the text layer. Values marked "(read from Fig. N, approx.)" were read off figures.

## Conditions

- Target PFAS: PFOS, 10 mg/L input for all column experiments (p.2 l.128-129).
- Co-PFAS: two-component set PFOS + 0.3 mg/L PFOA; four-component set PFOS + 0.1 mg/L each of PFOA, PFBA and PFTrDA (p.2 l.176-179; Table 1).
- Background electrolyte: 0.01 M NaCl (p.2 l.150-151).
- Porous medium: commercial natural quartz sand (p.2 l.152-155).
- Column conditions: unsaturated; water saturation 0.68-0.72 (Table 1). Saturated experiments A and B (single and multi-component) gave sorption data.
- pH: not reported. Temperature: not reported.
- Surface tension: Du Nouy ring tensiometer (Sigma 701), measured in 0.01 M NaCl (single PFOS; PFOS + 0.1 mg/L each co-PFAS) (p.2 l.158-163).
- K_IA method: moment analysis of breakthrough curves (p.3 l.406-415); K_IA from surface-tension data via Gibbs.
- Model: 1-D variably saturated flow and transport, with surfactant-induced flow, nonlinear rate-limited solid-phase sorption and rate-limited fluid-fluid adsorption, extended to multicomponent Langmuir competitive adsorption (p.2 l.201-210).
- Multicomponent Langmuir equation (Eq 1; printed garbled in text layer; reconstructed here; see Not available):
  K_ia,i = (gamma0 b_i / (R_g T)) (1/a_i) / (1 + sum_{j=1}^{m} C_j / a_j)
  where a_i and b_i are the Szyszkowski parameters of component i, m is the number of PFAS components, R_g the gas constant and T the temperature. Reduces to the single-component form for m = 1 (p.3 l.211-229).
- Szyszkowski parameters for PFOS: not printed in main text.
- Critical reference concentration for PFOS in 0.01 M NaCl: ~1 mg/L, defined as the concentration at which surface tension falls by 2.5% (p.4 l.452-455).

## K_i values

| PFAS | K_i (with units) | Electrolyte | pH | Conc. | Method | Source location |
|---|---|---|---|---|---|---|
| PFOS (alone), exp 1 | 0.0086 cm (K_IA-BTC) | 0.01 M NaCl | not reported | 10 mg/L input | Column breakthrough, moment analysis | Table 2, p.4 l.586-614 |
| PFOS (alone), exp 2 | 0.0090 cm (K_IA-BTC) | 0.01 M NaCl | not reported | 10 mg/L input | Column breakthrough, moment analysis | Table 2 |
| PFOS + 0.3 mg/L PFOA, exp 3 | 0.0034 cm | 0.01 M NaCl | not reported | 10 mg/L PFOS | Column breakthrough | Table 2 |
| PFOS + 0.3 mg/L PFOA, exp 4 | 0.0037 cm | 0.01 M NaCl | not reported | 10 mg/L PFOS | Column breakthrough | Table 2 |
| PFOS + 0.1 mg/L each PFOA, PFBA, PFTrDA, exp 5 | 0.0035 cm | 0.01 M NaCl | not reported | 10 mg/L PFOS | Column breakthrough | Table 2 |
| PFOS + 0.1 mg/L each PFOA, PFBA, PFTrDA, exp 6 | 0.0041 cm | 0.01 M NaCl | not reported | 10 mg/L PFOS | Column breakthrough | Table 2 |
| PFOS (alone and with co-PFAS, identical) | 0.0087 cm (K_IA-ST) | 0.01 M NaCl | not reported | 10 mg/L | Gibbs from surface tension | p.3 l.262-266 |
| PFOS (scaled model input) | 0.0035 cm (maximum K_IA used in model, scaled) | 0.01 M NaCl | not reported | Model | Model input, not measured | p.5 l.630-632 |
| PFOS (maximum, cited) | 0.026 cm | 0.01 M NaCl | not reported | Maximum | Cited from "Brusseau et al., 2021" (the ideal vs nonideal transport paper in the reference list, not the robustness paper) | p.5 l.727-729 |
| PFOS in TCE NAPL (McKenzie et al. 2016 data), K_IA from ST | Not printed in main text; values in SI Fig. S1 | 0.01 M NaCl with TCE NAPL | not reported | 2 ug/L input | Gibbs (PFOS-TCE interfacial tension, from Van Glubt & Brusseau 2021) and model prediction | p.5 l.661-683 |
| PFOS in TCE NAPL (Van Glubt & Brusseau 2021 data), K_IA from ST | Not printed in main text; values in SI Fig. S1 | 0.01 M NaCl with TCE NAPL | not reported | 10 mg/L input | Gibbs and model prediction | p.5 l.654-673 |

Text range of column-derived K_IA (all six experiments): 0.0034 to 0.0041 cm (p.4 l.415).

Effective K_IA of PFOS over transport: ranges from 0.0087 cm (10 mg/L) to the maximum (0.026 cm), a factor of ~3 (p.5 l.729-732).

## Surface tension data and fitted parameters

- Surface tension of PFOS in 0.01 M NaCl: three replicate sets (Fig. 1, figure-only, not extracted). PFOS + co-PFAS (0.1 mg/L each) coincides with PFOS alone (p.3 l.256-262).
- K_IA (ST-Gibbs) for PFOS at 10 mg/L: 0.0087 cm, identical for PFOS alone and PFOS + co-PFAS (p.3 l.262-268).
- Surface tension of co-PFAS (PFOA, PFBA, PFTrDA) scaled to PFOA surface activity (Fig. 2, figure-only); four data sets collapse onto one master curve described by the Szyszkowski fit to PFOA (p.3 l.269-280).
- Szyszkowski parameters (a, b) for PFOS and co-PFAS: not printed in main text (SI).
- Critical reference concentration for PFOS: ~1 mg/L at 2.5% surface-tension decrease (p.4 l.452-455).

## Column data

Table 1 (p.3, all values as printed; water saturation as printed):

| Exp | PFOA (mg/L) | PFBA (mg/L) | PFTrDA (mg/L) | Water saturation |
|---|---|---|---|---|
| 1 | - | - | - | 0.68 |
| 2 | - | - | - | 0.68 |
| 3 | 0.3 | - | - | 0.68 |
| 4 | 0.3 | - | - | 0.69 |
| 5 | 0.1 | 0.1 | 0.1 | 0.69 |
| 6 | 0.1 | 0.1 | 0.1 | 0.72 |
| A (saturated) | 0 | 0 | 0 | 1 |
| B (saturated) | 0.1 | 0.1 | 0.1 | 1 |

PFOS input in all experiments: 10 mg/L (p.2 l.128-129, Table 1 text).

Table 2 (p.4), K_IA from breakthrough (K_IA-BTC) and surface tension (K_IA-ST), cm:

| Exp | Co-PFAS | K_IA-BTC (cm) | K_IA-ST (cm) |
|---|---|---|---|
| 1 | None | 0.0086 | 0.0087 |
| 2 | None | 0.0090 | 0.0087 |
| 3 | PFOA | 0.0034 | 0.0087 |
| 4 | PFOA | 0.0037 | 0.0087 |
| 5 | 3PFCA (0.1 mg/L each PFOA, PFBA, PFTrDA) | 0.0035 | 0.0087 |
| 6 | 3PFCA | 0.0041 | 0.0087 |

Other column values:
- Saturated retardation factor of PFOS: < 1.4 (p.3 l.286-287); no K_d value printed.
- Saturated effluent recovery: 99.3-102.5% (p.4 l.402-404).
- Unsaturated effluent recovery and measured R: not printed in main text (Fig. 4 only).
- Nonreactive tracer: ideal transport, 1 pore volume (data not shown in text).
- Model-derived K_IA scaling: maximum 0.0035 cm used to represent reduced retention, versus 0.0087 cm from surface tension and single-solute PFOS transport (p.5 l.630-633).
- Surfactant-induced flow: insignificant under the experimental conditions (p.4 l.431-432).
- Co-PFAS effect on predicted retention with the multicomponent Langmuir model: minimal (p.5 l.636-638). Standard approach does not reproduce the observed reduction.
- Flow rate, pulse volume, column dimensions, interfacial area A_IA: not in main text (SI).

## Salt / pH / co-surfactant effects (numbers only)

- Salt: 0.01 M NaCl only. No other ionic strength or composition tested in this paper.
- pH: not reported.
- Co-PFAS (transport, 10 mg/L PFOS):
  - Alone: K_IA-BTC 0.0086 and 0.0090 (mean ~0.0088).
  - With 0.3 mg/L PFOA: 0.0034 and 0.0037.
  - With 0.1 mg/L each of PFOA, PFBA, PFTrDA: 0.0035 and 0.0041.
  - Ratio of co-PFAS to PFOS-alone K_IA-BTC (computed from printed values, not stated by authors): ~0.38 to ~0.47.
- Co-PFAS (surface tension, PFOS at 10 mg/L): K_IA-ST 0.0087 cm unchanged with co-PFAS (ratio 1.00).
- Low input concentration (NAPL systems, 2 ug/L): no competitive interfacial effect; single-solute K_IA predicted the data (p.5 l.679-683).
- Critical reference concentration for PFOS: ~1 mg/L (2.5% surface-tension decrease).

## Not available / in SI / garbled

- SI not available: Fig. S1 (NAPL-water K_IA and breakthrough predictions), SI experimental details (A_IA, water content, pore velocities, column dimensions, retardation method), Szyszkowski parameters.
- Eq 1 is garbled in the text layer (p.3 l.211-216). Reconstructed above; check against PDF p.3 before use.
- Fig. 1 (PFOS surface tension, three sets) and Fig. 2 (scaled co-PFAS surface tension): figure-only, not extracted.
- Fig. 4 (breakthrough curves): figure-only, not extracted.
- Water saturations listed in Table 1 are rounded to two decimals as printed.
- Table 2 K_IA-BTC for exps 1 and 2 (0.0086, 0.0090) are described in text as ~0.0088 (p.4 l.417).
- Text cites "Brusseau et al., 2021" for the PFOS maximum K_IA (0.026 cm); this matches the ideal vs nonideal paper in the reference list, not the robustness paper.
- Temperature and pH: not reported.
