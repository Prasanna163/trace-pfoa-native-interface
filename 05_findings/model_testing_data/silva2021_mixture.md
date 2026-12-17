# silva2021_mixture: Air-water interfacial adsorption coefficients for PFAS when present as a multi-component mixture

Source: Silva J.A.K., Martin W.A., McCray J.E., Journal of Contaminant Hydrology 236 (2021) 103731. Main text only. Page references are to the journal page numbers in the text layer. Values marked "(read from Fig. N, approx.)" were read off figures.

## Conditions

- Method: surface tension (du Nouy ring, ASTM D1331) and Gibbs analysis (k_aw). No column or transport experiments in this paper.
- Solvent: simulated groundwater (SGW) made from DI water with NaHCO3 48 mg/L, CaSO4·2H2O 30 mg/L, MgSO4 30 mg/L, KCl 2 mg/L. pH 7.3; ionic strength 0.023 M (text p.2 l.172-175).
- Temperature: "temperature of measurement", value not stated.
- Compounds (free acids; Sigma-Aldrich): PFPeA, PFHpA, PFOA, PFDA, PFNA, PFOS, PFHxS, PFBS (text p.2 l.157-164). PFDA is listed twice in the text (typo).
- Mixtures: binary PFCA mixtures (labelled in mol %, e.g. 10-90, 50-50), one ternary set (PFDA-PFOA-PFPeA; labels 34-32-34, 12-23-65, 52-18-29; composition basis not stated explicitly), an 8-component equimolar PFCA+PFSA mixture, and an equimolar "literature mixture" (Schaefer et al. 2019 components; values not provided).
- Equations (as printed in text layer):
  - Eq 1 (Szyszkowski): gamma = gamma0 - b ln(1 + Cw/a). a and b are fit parameters; gamma0 is the surface tension of water at the ionic strength used. p.2 l.189-198.
  - Eq 2 (Gibbs): k_aw = Gamma/Cw = -(1/RT) (d gamma / d Cw)_T. Units cm (cm3/cm2). p.2 l.203-220.
  - Eq 3 (Langmuir-Szyszkowski): gamma = gamma0 - gamma0 RT Gamma_max ln(1 + K_L Cw). Text states a = 1/K_L and b = gamma0 RT Gamma_max. p.3 l.239-247.
  - Eq 4 (Langmuir): Gamma = Gamma_max K_L Cw / (1 + K_L Cw). p.3 l.251-253.
  - Eq 5 (area per molecule): A_m (nm2) = 10^x / (Gamma_max N_A). The exponent in the text layer reads "1014"; values in Table 1 are consistent with 10^18 (checked: Gamma_max 4.81e-6 mol/m2 gives 0.345 nm2 in Table 1). Treat the exponent as 18 unless checked in PDF. p.3 l.275-282.
  - Eq 6: X1S = (A_m,mix - A_m,min) / (A_m,max - A_m,min); X2S = 1 - X1S. p.3 l.283-293.
  - Eq 7 (extended Langmuir, EL): Gamma_e,i = Gamma_max,i K_L,i Cw,i / (1 + sum_j K_L,j Cw,j). p.3 l.305-312.
  - Eq 8 (modified EL, numbered 8 in text): Gamma_e,i = Gamma_max,i K_L,i Cw,i / (1 + sum_j K_L,j (Cw,j / eta_L,j)). p.8 l.1250-1260.
  - Eq 8 (Langmuir-Freundlich, second Eq 8 in text): Gamma = Gamma_max (K_LF Cw)^M_LF / (1 + (K_LF Cw)^M_LF). p.9 l.1393-1395.

## K_i values

The paper's k_aw values appear only in figures (Figs 2, 3, 4, 7, 8; y-axis "kaw (cm)"). No k_aw values are tabulated in the text.

| PFAS | K_i (with units) | Electrolyte | pH | Conc. | Method | Source location |
|---|---|---|---|---|---|---|
| All PFCA/PFSA (monocomponent and mixtures) | Not tabulated; figure-only (k_aw in cm vs Cw) | SGW | 7.3 | 1e-7 to ~10 mg/L | Gibbs from Szyszkowski/Langmuir fit | Figs 2, 3, 4, 7, 8 (not read) |
| PFCA binary and ternary mixtures | Text: k_aw can fall by up to an order of magnitude as Cw approaches ~10 mg/L | SGW | 7.3 | Up to ~10 mg/L | Gibbs + EL model | p.5 l.621-626 |
| PFOA, PFOS (monocomponent, used in Fig. 8 comparison) | Langmuir and LF curves, figure only | 0.01 M NaCl (Schaefer et al. 2019 basis) | not stated | ug/L to mg/L | Schaefer et al. 2019 data; LF model | p.10 l.1374-1408; Fig. 8 |
| PFDA, PFNA (8-component) | Figure only | SGW | 7.3 | Up to ~10 mg/L | EL model | Fig. 4 |

## Surface tension data and fitted parameters

Table 1 (text p.5 l.655-891; read from table, all values as printed). Columns: n (sample size), R2, chi2, K_L (L/mol), Gamma_max (mol/m2), A_min (nm2), X1S, X2S. "-" = not applicable.

| Solute / mixture | Condition | n | R2 | chi2 | K_L (L/mol) | Gamma_max (mol/m2) | A_min (nm2) | X1S | X2S |
|---|---|---|---|---|---|---|---|---|---|
| PFDA | single | 10 | 0.997 | 0.03 | 1.67 ± 0.08 × 10^5 | 4.81 ± 0.06 × 10^-6 | 0.345 | - | - |
| PFNA | single | 10 | 0.999 | 0.16 | 5.13 ± 0.37 × 10^4 | 5.10 ± 0.06 × 10^-6 | 0.325 | - | - |
| PFOA | single | 7 | 0.999 | 0.07 | 8.33 ± 0.33 × 10^3 | 5.54 ± 0.18 × 10^-6 | 0.300 | - | - |
| PFHpA | single | 10 | 0.999 | 0.04 | 1.33 ± 0.03 × 10^3 | 5.83 ± 0.01 × 10^-6 | 0.285 | - | - |
| PFPeA | single | 11 | 0.999 | 0.03 | 7.75 ± 0.34 × 10^1 | 7.00 ± 0.14 × 10^-6 | 0.237 | - | - |
| PFOS | single | 10 | 0.999 | 0.04 | 1.37 ± 0.02 × 10^5 | 3.50 ± 0.15 × 10^-6 | 0.474 | - | - |
| PFHxS | single | 9 | 0.999 | 0.03 | 2.50 ± 0.15 × 10^3 | 4.08 ± 0.09 × 10^-6 | 0.407 | - | - |
| PFBS | single | 9 | 0.999 | 0.01 | 1.25 ± 0.07 × 10^2 | 4.38 ± 0.06 × 10^-6 | 0.380 | - | - |
| PFDA-PFNA | 10-90 | 8 | 0.996 | 0.04 | 1.43 ± 0.09 × 10^5 | 5.08 ± 0.03 × 10^-6 | 0.327 | 0.18 | 0.82 |
| PFDA-PFNA | 50-50 | 9 | 0.997 | 0.09 | 1.15 ± 0.13 × 10^5 | 4.99 ± 0.03 × 10^-6 | 0.333 | 0.79 | 0.21 |
| PFDA-PFOA | 5-95 | 8 | 0.999 | 0.10 | 1.51 ± 0.08 × 10^4 | 5.25 ± 0.03 × 10^-6 | 0.316 | 0.49 | 0.51 |
| PFDA-PFOA | 25-75 | 10 | 0.999 | 0.04 | 4.47 ± 0.12 × 10^4 | 4.93 ± 0.03 × 10^-6 | 0.337 | 0.85 | 0.15 |
| PFDA-PFOA | 50-50 | 10 | 0.999 | 0.09 | 9.44 ± 0.34 × 10^4 | 4.84 ± 0.01 × 10^-6 | 0.343 | 0.95 | 0.05 |
| PFDA-PFOA | 75-25 | 10 | 0.999 | 0.04 | 1.41 ± 0.06 × 10^5 | 4.81 ± 0.03 × 10^-6 | 0.345 | 0.98 | 0.02 |
| PFDA-PFHpA | 10-90 | 7 | 0.996 | 0.15 | 4.54 ± 0.08 × 10^4 | 4.90 ± 0.09 × 10^-6 | 0.339 | 0.90 | 0.10 |
| PFDA-PFHpA | 50-50 | 7 | 0.999 | 0.09 | 1.49 ± 0.16 × 10^5 | 4.81 ± 0.15 × 10^-6 | 0.345 | 0.99 | 0.01 |
| PFDA-PFPeA | 5-95 | 9 | 0.999 | 0.14 | 1.80 ± 0.14 × 10^4 | 4.96 ± 0.14 × 10^-6 | 0.335 | 0.91 | 0.09 |
| PFDA-PFPeA | 25-75 | 9 | 0.999 | 0.07 | 6.25 ± 0.19 × 10^4 | 4.87 ± 0.06 × 10^-6 | 0.341 | 0.94 | 0.06 |
| PFDA-PFPeA | 50-50 | 9 | 0.999 | 0.03 | 1.12 ± 0.03 × 10^5 | 4.81 ± 0.03 × 10^-6 | 0.345 | 1 | 0 |
| PFDA-PFOA-PFPeA | 34-32-34 | 9 | 0.998 | 0.10 | 5.49 ± 0.11 × 10^4 | 4.93 ± 0.06 × 10^-6 | 0.337 | - | - |
| PFDA-PFOA-PFPeA | 12-23-65 | 8 | 0.999 | 0.04 | 2.33 ± 0.15 × 10^4 | 4.96 ± 0.06 × 10^-6 | 0.335 | - | - |
| PFDA-PFOA-PFPeA | 52-18-29 | 9 | 0.998 | 0.05 | 8.30 ± 0.36 × 10^4 | 4.81 ± 0.03 × 10^-6 | 0.345 | - | - |
| 8-component | equimolar | 9 | 0.998 | 0.06 | 7.69 ± 0.54 × 10^4 | 4.38 ± 0.14 × 10^-6 | 0.379 | - | - |
| Literature mixture | equimolar | 6 | 0.978 | 0.12 | 4.76 ± 0.59 × 10^3 | 3.50 ± 0.26 × 10^-6 | 0.474 | - | - |

Notes:
- The Szyszkowski a and b values are not printed. Per the text (p.3 l.246-248) a = 1/K_L and b = gamma0 RT Gamma_max, so they could be derived, but the paper does not report them.
- Surface tension data points (gamma vs C) are figure-only (Figs 1, 3, 4). Not extracted.
- Modified-EL interaction parameters (p.8 l.1266-1272): eta_L = 0.6 (PFDA), 0.65 (PFOS), 0.7 (PFNA), others unity, for the 8-component mixture; eta_L = 1.12 (PFOS) for the literature mixture; others unity.
- LF parameters (p.9 l.1404-1407): M_LF = 0.6 (PFOS) and 0.67 (PFOA), chosen to match the Schaefer et al. 2019 slope. K_LF set to the monocomponent K_L for PFOS and PFOA.
- RMSEP (mol/m2 implied, text p.9 l.1193-1204): 8-component, EL: 2.37e-6 (RMSEP within Cw<10 mg/L: 1.43e-6). Literature mixture, EL: 1.28e-6 (within Cw<10: 1.11e-7). 8-component, modified EL: 2.63e-7 (within Cw<10: 8.67e-8). Literature mixture, modified EL: 1.39e-6 (within Cw<10: 9.18e-8).
- Schaefer et al. (2019) kaw values for PFAS at ug/L to ng/L: figure only (Fig. 8), not extracted. "Values not provided" for the literature mixture (Fig. 5 caption).

## Column data

None. No column or transport experiment in this paper. Transport relevance is inferred from k_aw(Cw) calculations.

Text-derived pore-water concentrations (paper's own calculation, not measured; p.2 l.120-136):
- PFOS: soil concentration up to 4 and 36 mg/kg; kd = 1.15 L/kg (Ferrey et al. 2012) gives Cpw up to 3.3 and 30 mg/L.
- PFOA: soil 3-10 mg/kg; kd 0.27-0.6 L/kg gives Cpw 5 to 16.7 mg/L.
- Reported phreatic groundwater: PFOA 6.5 mg/L (Naval Air Station Fallon); PFOS 0.5-6.4 mg/L (Joint Base Cape Cod).

## Salt / pH / co-surfactant effects (numbers only)

- Ionic strength and pH: single condition only (SGW, I = 0.023 M, pH 7.3). No salt or pH variation in this paper.
- Co-component (mixture) effects, numbers from text:
  - PFCA binary mixtures: k_aw of less surface-active components falls by up to an order of magnitude as Cw approaches ~10 mg/L (p.5 l.624-626).
  - PFDA and PFOA (50-50): PFDA surface adsorption dominant; PFDA k_aw follows its monocomponent curve over the whole environmental range (p.5 l.631-634).
  - PFDA-PFOA-PFPeA ternary: k_aw of PFOA and PFPeA falls by up to an order of magnitude as Cw approaches 10 mg/L (p.6 l.909-911).
  - Composition effects (Table 1): PFDA surface mole fraction X1S ranges from 0.18 (PFDA-PFNA 10-90) to 1.00 (PFDA-PFPeA 50-50); for PFDA-PFOA it runs 0.49 (5-95) to 0.98 (75-25).
  - Surface-tension "Am" ratio: sulfonates have larger A_min than carboxylates at equal chain length (text p.6 l.932-935; A_min values in Table 1).

## Not available / in SI / garbled

- Figure-only data not extracted: surface tension vs C (Figs 1, 3, 4), k_aw vs Cw (Figs 2-4, 7, 8), surface composition (Figs 5-6), Schaefer et al. 2019 values (Fig. 8).
- Szyszkowski a and b: not printed.
- Temperature of measurement: not stated.
- Composition basis (mol %) for ternary and 8-component labels: not stated explicitly.
- Eq 5 exponent garbled in text layer (see Conditions).
- Two equations are numbered 8 (modified EL and LF).
- PFDA is listed twice in the materials list (typo).
- No SI reference given for data; none checked.
