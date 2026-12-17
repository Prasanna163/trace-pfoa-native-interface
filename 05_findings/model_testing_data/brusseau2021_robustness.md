# brusseau2021_robustness: Examining the robustness and concentration dependency of PFAS air-water and NAPL-water interfacial adsorption coefficients

Source: Brusseau M.L., Water Research 190 (2021) 116778. Review/aggregation paper. Main text only; SI not available. Page references are to the journal page numbers in the text layer. Values marked "(read from Fig. N, approx.)" were read off figures and are not tabulated in the paper.

## Conditions

- Data sets: (a) direct high-resolution measurements of surfactant adsorption (Gamma) compiled from the literature (11 methods, air-water and NAPL-water); (b) K_IA from unsaturated miscible-displacement column experiments (PFOA, PFOS, APMO; SdDBS in glass beads; PFOS NAPL-water with decane, from Brusseau et al. 2019a); (c) K_IA from Gibbs analysis of PFOA surface tension ("ST-Gibbs"). Text p.3 l.316-339.
- Electrolyte: 0.01 M NaCl is the reference condition for the PFOA comparison. The transport set spans ionic strengths 1.5, 5, 10 and 30 mM, NaCl and CaCl2 (text p.8 l.801-805).
- pH: transport set spans pH 5-8 (text p.8 l.803). No per-point pH given.
- Temperature: not stated in the main text (T appears only as a symbol in Eqs 2-3).
- Water saturation: transport experiments ~0.65 (text p.6 l.611); transport set 0.4-0.86 (text p.8 l.804).
- Gibbs coefficient x: 1 for nonionic surfactants or ionic surfactants with excess electrolyte; 2 for ionic surfactants without excess electrolyte, e.g. deionised water (text p.2 l.168-170).
- Reference PFOA condition used for cross-method comparison: 0.01 M NaCl, aqueous concentration 10 ug/L (text p.8 l.816-817).
- Equations (text layer; Eq 2 and Eq 3 are garbled, reconstructed as noted):
  - Eq 1: K_IA = Gamma / C (units cm; Gamma mol/cm2, C mol/cm3). Text p.2 l.152-154.
  - Eq 2: Gamma = -(1/(xRT)) d(gamma)/d(ln C). Text p.2 l.157-164 (printed with garbled layout).
  - Eq 3: K_IA = -(1/(xRT)) d(gamma)/dC (= Gamma/C). Text p.2 l.171-180. The printed intermediate form "-1/(xRT) C d(gamma)/d(lnC)" is garbled; the outer equality is the usable form.
  - Eq 4: R = 1 + K_d rho_b / theta_w + K_IA A_IA / theta_w. K_d in cm3/g, rho_b in g/cm3, theta_w volumetric water content, A_IA in cm2/cm3. Text p.4 l.349-354.
  - Eq 5: K_IA^0 = K_IA A_IA / theta_w (dimensionless). Text p.4 l.359-364.
- Stated maximum-limit concentrations: K_IA slope begins to decrease above 1e-4 M and is constant above 1e-5 M, constant over more than 1.5 orders of magnitude (text p.5-6 l.545-547).

## K_i values

Column and ST values for PFOA at the reference condition (0.01 M NaCl, 10 ug/L):

| PFAS | K_i (with units) | Electrolyte | pH | Conc. | Method | Source location |
|---|---|---|---|---|---|---|
| PFOA | 0.0032 cm (95% range 0.0030-0.0034) | 0.01 M NaCl | not stated | 10 ug/L | Direct: neutron reflectometry (NR) | p.8 l.814-826 |
| PFOA | 0.0033 cm (0.0028-0.0038) | 0.01 M NaCl | not stated | 10 ug/L | Transport, column (7 experiments, 95% CI) | p.8 l.814-826; p.6 l.660-664 (CI); also cited p.6 l.671 |
| PFOA | 0.0032 cm (0.0024-0.0040) | 0.01 M NaCl | not stated | 10 ug/L | ST-Gibbs (surface tension) | p.8 l.814-826 |

Other values in the paper:

| PFAS | K_i (with units) | Electrolyte | pH | Conc. | Method | Source location |
|---|---|---|---|---|---|---|
| PFOA, PFOS, APMO (transport, 41 K_IA points total) | Range approx. 0.0008 to 0.02 cm (read from Fig. 8, approx.), one-to-one with ST-Gibbs | 0.01 M NaCl plus 1.5-30 mM NaCl and CaCl2 | 5-8 | Varies | Transport (column) vs ST-Gibbs | p.8 l.799-813; Fig. 8 |
| PFOA, PFOS, APMO | Normalised K_IA (K_IA / reference maximum); not absolute | 0.01 M NaCl | not stated | Varies, ~0.01-10 mg/L | Transport (column), normalised | Fig. 6 (read from Fig. 6, approx.; normalised only) |
| PFOA, PFNA, C6F13PEO, hydrocarbon surfactants | Normalised K_IA/K_IA,max vs aqueous concentration | various | various | 1e-7 to ~1e-2 M | Direct measurements, normalised | Fig. 3 (normalised only) |
| PFOS (air-water and NAPL-water with decane) | Not tabulated; stated to be consistent with each other | 0.01 M NaCl | not stated | not stated | Transport (column) | p.6 l.671-673 (no number given in text) |
| PFOS (ST-Gibbs, cited) | Not stated in this paper | - | - | - | - | Not in this paper |

Concentration dependence (K_IA at lower concentrations): K_IA approaches constant maximum values at low concentration; K_IA^0 (normalised to 1 mg/L) reaches maximum at ~0.1 to 1 mg/L (p.8 l.772-773). K_IA approaches ~95% of maximum at ~10% surface coverage (p.9 l.872-873).

Critical reference concentrations (inflection points of surface tension curves, from text p.5 l.391-393): PFOS 3.3e-6 M, PFOA 3.3e-5 M, APMO 7.3e-5 M.

Surface-tension scaling factors relative to PFOA (text p.5 l.428-429): PFOS 10, APMO 0.45.

Direct-measurement data sets (method, surfactant, legend of Fig. 2, read from figure, approx.; full list and scaling factors/Gamma_max are in SI Table SI-1): C8Tempo (HTV and BAM, air-water); DTAB (surface potential, O-W); CTAB (radiotracer, O-W); SDS (NR, IRRAS, NICISS, VSFS, bubble, emulsion O-W, RT); SDBS (microtome); "STDO" (IRRAS, legend reads this way); C6F13PEO (NR); PFNA (NR); PFOA (NR). Text: 11 methods, 3 NAPL-water data sets, measured surface coverage 100% to ~0.6% (p.4 l.469-473).

## Surface tension data and fitted parameters

- No surface-tension (gamma vs C) points are tabulated in the main text. Fig. 1 (C8Tempo, reproduced from Malec et al. 2004) and Fig. 2 (normalised data) are figure-only.
- Langmuir isotherm: fitted to the PFOA NR data only (p.8 l.837-839, Fig. 5 caption). Fitted parameter values (K_L, Gamma_max) are not printed in the main text. No explicit Langmuir equation is printed in the main text.
- Szyszkowski fit to PFOA surface tension: not reported in main text (SI-2, not available).
- Gibbs-derived inflection-point concentrations and scaling factors: see K_i section above.
- Surface coverage at which surface tension starts to fall: ~10% coverage (p.9 l.896-898).
- Gamma_max for each data set: in SI Table SI-1, not available.

## Column data

- Medium: commercially available natural, well-sorted quartz sand (p.6 l.579-581); SdDBS in unsaturated glass beads (El Ouni et al. 2021; no measurable surface roughness, p.7 l.649-657).
- Water saturation: ~0.65 for the sand experiments (Table SI-3; text p.6 l.611). Range 0.4-0.86 across the 41 transport tests (p.8 l.804).
- Air-water interfacial area A_IA:
  - Total column air-water interfacial area for the sand: ~3800 to 7500 cm2, depending on column volume (p.6 l.598-600).
  - Specific A_IA (printed as cm^-1, i.e. cm2/cm3): measured values ~30 to ~100 (Table SI-3); XMT values are the smallest; tracer-based values 70-100 at saturation ~0.65; most relevant 87 (miscible-displacement interfacial tracer, text cites "row 3 in Table 1"); mean of 6 tracer tests 85, 95% CI +/- 9.7 (p.6 l.630-637).
  - Uncertainty in A_IA: 11% (95% CI) from tracer tests (p.6 l.636-637). Uncertainty in theta_w: <1%.
- Solid-phase K_d: very low for these PFAS and sand; quantified in Van Glubt et al. 2021 (not numeric in main text).
- Retardation factors R: not tabulated in main text. Predicted R from NR or ST-Gibbs K_IA "match the measured R (data not shown)" (p.8 l.826-829).
- PFOA: 7 transport experiments at 10 ug/L (replicates and different water content, pore velocity, solution conditions); 95% CI within the symbol size in Fig. 4 (p.6 l.661-664).
- Concentration span of transport-measured data: relative surface coverage ~100% to ~0.01% (p.6 l.673-675). Combined directly measured plus transport data span ~6.5 orders of magnitude in aqueous concentration (p.7 l.703-704).
- Normalised K_IA^0 vs concentration (Fig. 7; normalised to K_IA^0 at 1 mg/L; read from Fig. 7, approx.):
  - PFOA: ~1.2 at 0.01 mg/L, ~1.17 at 0.1 mg/L, ~1.05 at 1 mg/L, ~0.5 at 10 mg/L.
  - PFOS: ~1.2 at 0.1 mg/L (highest), ~0.45 at 10 mg/L.
  - APMO: ~1.0-1.1 at 0.01-1 mg/L, ~0.4-0.8 at 10 mg/L.
  - The paper states the values are not scaled and that the three curves follow their respective surface-activity differences (p.8 l.773-777).
- Flow rates, pulse volumes, column dimensions and input concentrations per experiment: not in main text (SI-1, SI-3).

## Salt / pH / co-surfactant effects (numbers only)

- Salt: 0.01 M NaCl reference K_IA 0.0032 (ST-Gibbs), 0.0033 (transport), 0.0032 (NR), all at 10 ug/L (p.8 l.824-826). No salt-specific K_IA values are printed beyond the 41-point consistency plot (Fig. 8).
- Ionic strengths tested in the transport set: 1.5, 5, 10, 30 mM; NaCl and CaCl2; pH 5-8 (p.8 l.801-803). Transport K_IA agreed with ST-Gibbs across these conditions (Fig. 8, one-to-one). No separate numerical salt or pH effect is quoted.
- Scaling factors relative to PFOA (surface activity): PFOS 10, APMO 0.45 (p.5 l.428-429).
- Co-surfactant effects: none tested in this paper.

## Not available / in SI / garbled

- SI not available: Table SI-1 (direct data sets, scaling factors, Gamma_max, method list), Table SI-2 (acronyms), Table SI-3 (A_IA values, water saturations), SI-1 (transport reprocessing), SI-2 (ST-Gibbs and new PFOA surface tension), SI-3 and SI-4 (uncertainty), Figs SI-1 to SI-6.
- "Table 1" is cited in the text (p.6 l.634, "row 3 in Table 1"). No Table 1 appears in the text layer; not checked in PDF pages 1-4, 9-10. Possibly an SI table.
- Eq 2 and Eq 3 are garbled in the text layer (see Conditions); reconstructed from the surrounding text.
- Eq 1 gives K_IA units as cm; A_IA is printed as cm^-1 in the text (dimensionally cm2/cm3).
- Figure values: Figs 3, 6 and 7 are normalised (K_IA/K_IA,max or K_IA^0 normalised), so absolute K_IA cannot be read from them. Fig. 8 gives absolute values, read approx. only.
- Per-experiment K_IA, R, water saturation, A_IA and input concentration for the 41 transport points are not in the main text.
- Temperature: not stated.
- Langmuir fit parameters: not printed.
- Figs 4 and 5 (log-log Gamma/Gamma_max vs C) were not digitised.
