# yan2020_genx: Transport of GenX in Saturated and Unsaturated Porous Media

Source: Yan N., Ji Y., Zhang B., Zheng X., Brusseau M.L., Environmental Science & Technology 54 (2020) 11876-11885. Main text only; SI not available. Page references are to the journal page numbers in the text layer. Values marked "(read from Fig. N, approx.)" were read off figures.

## Conditions

- Compounds: GenX-acid (perfluoro(2-methyl-3-oxahexanoic) acid, CAS 13252-13-6) and NH4-GenX (CAS 62037-80-3), both 95-97% purity; PFOA and PFOS used for comparison in selected experiments (p.2 l.94-100).
- Columns: acrylic, 15 cm long, 2.6 cm inner diameter; saturated and unsaturated, vertical (p.3 l.305-308, 350-352).
- Flow: 1 mL/min for saturated experiments; equivalent to mean pore-water velocity ~25 cm/h (p.3 l.363-364).
- Unsaturated: steady state by vacuum drainage or two-pump drainage; water content measured by column mass (p.3 l.366-387).
- Electrolyte:
  - Sand: 0.01 M NaCl (p.2 l.119-121).
  - Soils (Eustis, Vinton, QD1, QD2): synthetic groundwater (SGW) with Na+ 50, Ca2+ 36, Mg2+ 25, NO3- 6, Cl- 60, CO3/HCO3- 133, SO4 2- 99 mg/L; pH 7.7; ionic strength 0.01 M (p.2 l.122-131).
- Surface tension: DI water, 0.01 M NaCl, and SGW; Du Nouy ring (Surface Tensiomat 21); three replicate readings within 1% (p.2 l.134-140).
- Temperature: not stated.
- pH: 7.7 for SGW only; not reported for DI water or 0.01 M NaCl.
- Input concentrations C0: 10 ug/L, 1 mg/L and 10 mg/L (columns; p.3 l.316-318). Table 2 lists them as 0.01, 1 and 10 mg/L.
- Batch: solution/soil ratio 2:1; initial concentrations 10 ug/L, 100 ug/L, 1 mg/L, 10 mg/L; results indeterminate (p.2 l.224-240).
- Equations (text layer; garbled, reconstructed here):
  - Eq 1 (Gibbs): Gamma = -(1/(xRT)) d(gamma)/d(ln C) (p.2 l.141-153). x = 1 for nonionic surfactants or ionic surfactants with excess electrolyte; x = 2 for ionic surfactants without excess electrolyte (e.g. DI water). Gamma in mol/cm2.
  - Eq 2 (K_i): K_i = Gamma / C = -(1/(xRT C)) d(gamma)/d(ln C) (p.2 l.164-183). Text: "K_i is the interfacial adsorption coefficient (cm)".
  - Eq 3 (Szyszkowski, reconstructed from garbled layer): gamma = gamma0 - B ln(1 + C/A). A and B are compound- and series-specific variables; gamma0 is the surface tension at [PFAS] = 0 (p.2 l.193-221).
  - Eq 4 (retardation): R = 1 + K_d rho_b/theta_w + K_i A_aw/theta_w (p.3 l.419-434). K_i is printed as cm3/cm2 here; A_aw in cm2/cm3; K_d in cm3/g.
  - F_awia = (R - 1 - K_d rho_b/theta_w)/(R - 1) = (K_i A_aw/theta_w)/(R - 1). AWIA = K_i A_aw/theta_w (p.4 l.473-476).
- Mass-transfer parameters (predictive model): Damkohler number omega = alpha_nw L / q (p.4 l.519-527). Sets: alpha_nw = 50, omega = 100 (instantaneous); alpha_nw = 2, omega = 5; alpha_nw = 0.2, omega = 0.5 (p.4 l.512-518).

## K_i values

Maximum K_i from surface tension (Szyszkowski-derived, p.7 l.559-562 and p.8 l.929-933):

| PFAS | K_i (with units) | Electrolyte | pH | Conc. | Method | Source location |
|---|---|---|---|---|---|---|
| GenX-acid | 0.00023 cm (maximum) | DI water | not reported | Maximum (concentration-independent below ~10 mg/L) | ST-Gibbs | p.7 l.559-561 |
| GenX-acid | 0.00043 cm (maximum) | 0.01 M NaCl | not reported | Maximum | ST-Gibbs | p.7 l.559-561 |
| GenX-acid | 0.0006 cm (maximum) | SGW | 7.7 | Maximum | ST-Gibbs | p.7 l.559-561 |
| NH4-GenX | 0.00014 cm (maximum) | DI water | not reported | Maximum | ST-Gibbs | p.7 l.561-562 |
| NH4-GenX | 0.001 cm (maximum) | 0.01 M NaCl | not reported | Maximum | ST-Gibbs | p.7 l.561-562 |
| NH4-GenX | 0.002 cm (maximum) | SGW | 7.7 | Maximum | ST-Gibbs | p.7 l.561-562 |

Column-derived K_i (unsaturated experiments, via Eq 4, from Table 2 R and K_d):

| PFAS | K_i (with units) | Electrolyte | pH | Conc. | Method | Source location |
|---|---|---|---|---|---|---|
| NH4-GenX (mean of lowest C0 unsaturated experiments, sand and QD2) | 0.001 (printed "cm-1") | 0.01 M NaCl (sand) | not reported | 0.01 mg/L (10 ug/L) | Column, moment analysis + Eq 4 | p.8 l.928-933 |

Text note: this column-derived mean (0.001) "matches the maximum K_i of 0.001 cm-1 determined from the measured surface-tension data" for NH4-GenX in 0.01 M NaCl (p.8 l.930-933).

K_i change with concentration: approximately 2 orders of magnitude over the concentration range; minimal change below ~10 mg/L (p.7 l.549-553; SI Fig. S1). Concentration at which K_i approaches its maximum is above that of PFOA (PFOA: <1 mg/L) (p.7 l.554-558).

## Surface tension data and fitted parameters

- Surface tension: GenX-acid and NH4-GenX in DI water, 0.01 M NaCl and SGW (Fig. 1, figure-only, not extracted).
- Szyszkowski fit: "good fits" (p.7 l.546-547). Fitted A and B values: not printed in main text (SI).
- Maximum K_i (ST-Gibbs): see K_i table above.
- QSPR comparison (Brusseau 2019 models; text p.7 l.594-604): measured maximum log K_i for DI water -3.9 vs predicted -4.1 (original model); measured maximum log K_i for 0.01 M NaCl -3.1 vs predicted -3.4 (revised, salt-accounting model).
- Ratio of maximum K_i across electrolytes (text, p.7 l.563-565):
  - GenX-acid: SGW about 3 times DI water (0.0006 vs 0.00023).
  - NH4-GenX: SGW about 14 times DI water (0.002 vs 0.00014).

## Column data

Table 2 (p.8-9, printed; "Input concentration" as printed in mg/L; WS = water saturation; AWIA = K_i A_aw / theta_w; F_awia = fraction of retention from air-water interface):

Sand (quartz; 0.01 M NaCl):

| Exp | C0 (mg/L) | WS | Recovery (%) | Measured R | F_awia | AWIA |
|---|---|---|---|---|---|---|
| 1 | 0.01 | 1 | 96 | 1.08 | - | - |
| 2 | 0.01 | 1 | 95 | 1.10 | - | - |
| 3 | 1 | 1 | 93 | 1.04 | - | - |
| 4 | 1 | 1 | 95 | 1.06 | - | - |
| 5 | 10 | 1 | 101 | 1.05 | - | - |
| 6 | 10 | 1 | 95 | 1.06 | - | - |
| 7 | 0.01 | 0.65 | 97 | 1.47 | 0.69 | 0.33 |
| 8 | 0.01 | 0.59 | 98 | 1.48 | 0.67 | 0.32 |
| 9 | 1 | 0.63 | 97 | 1.41 | 0.80 | 0.33 |
| 10 | 1 | 0.68 | 95 | 1.38 | 0.80 | 0.30 |
| 11 | 10 | 0.64 | 96 | 1.53 | 0.80 | 0.43 |
| 12 | 10 | 0.63 | 98 | 1.34 | 0.79 | 0.27 |

Eustis soil:

| Exp | C0 (mg/L) | WS | Recovery (%) | Measured R | F_awia | AWIA |
|---|---|---|---|---|---|---|
| 1 | 10 | 1 | 100 | 1.40 | - | - |
| 2 | 10 | 0.74 | 93 | 2.25 | 0.58 | 0.73 |

Vinton soil:

| Exp | C0 (mg/L) | WS | Recovery (%) | Measured R | F_awia | AWIA |
|---|---|---|---|---|---|---|
| 1 | 10 | 1 | 94 | 2.20 | - | - |
| 2 | 10 | 0.68 | 99 | 3.30 | 0.24 | 0.56 |

QD2 (vadose zone sediment):

| Exp | C0 (mg/L) | WS | Recovery (%) | Measured R | F_awia | AWIA |
|---|---|---|---|---|---|---|
| 1 | 0.01 | 1 | 93 | 1.04 | - | - |
| 2 | 10 | 1 | 96 | 1.03 | - | - |
| 3 | 0.01 | 0.81 | 93 | 1.16 | 0.62 | 0.1 |
| 4 | 10 | 0.76 | 96 | 1.15 | 0.72 | 0.11 |

QD1 (surface soil; unsaturated not possible, high moisture retention):

| Exp | C0 (mg/L) | WS | Recovery (%) | Measured R | F_awia | AWIA |
|---|---|---|---|---|---|---|
| 1 | 0.01 | 1 | 100 | 1.09 | - | - |
| 2 | 10 | 1 | 100 | 1.08 | - | - |

Other column values (text):
- Saturated K_d (cm3/g): QD2 0.02, sand 0.03, QD1 0.04, Eustis 0.08, Vinton 0.32 (p.4 l.640-643). Conditions per medium (C0) not specified in this sentence.
- Sand K_d at C0 = 10, 1 and 0.01 mg/L: 0.014, 0.016 and 0.029 cm3/g (p.5 l.715-716); Freundlich N = 0.89 (p.5 l.718-719).
- Saturated R: 1.03 to 1.4 for sand, QD1, QD2, Eustis; Vinton 2.2 (p.4 l.638-640).
- Log Koc (text, based on f_oc): QD2 1.48, sand 1.86, QD1 0.24, Eustis 1.34, Vinton 2.55; regression prediction 1.8 (p.4 l.646-652).
- Comparison K_d at C0 = 1 mg/L, sand: PFOA 0.08, PFOS 0.17 cm3/g, GenX 0.02 (p.5 l.680-683). At C0 = 10 mg/L, Eustis: PFOA 0.1, PFOS 0.4, GenX 0.08 cm3/g (p.5 l.684-687).
- Rate coefficient for solid-phase sorption (two-domain model): first-order 0.3 to ~1 h-1 (p.5 l.737-738).
- Air-water interfacial area for the sand at the GenX water saturations: 90-100 cm-1 (prior research, p.5 l.769-771).
- AWIA contribution to total retention (unsaturated): 58-80% in sand, QD2 and Eustis; 24% in Vinton (p.5 l.754-757).
- Retardation factors: "<~3" overall (abstract); unsaturated Vinton R = 3.30 (highest).
- Recovery range: 93-101% (Table 2).
- Predictive unsaturated simulations: AWIA treated as instantaneous (omega = 100), moderately rate-limited (omega = 5), or strongly rate-limited (omega = 0.5). Instantaneous and moderate cases matched data; omega = 0.5 deviated (p.8 l.944-961).

## Salt / pH / co-surfactant effects (numbers only)

- Electrolyte effect on maximum K_i (ST-Gibbs, from printed values):
  - GenX-acid: DI 0.00023, NaCl 0.00043, SGW 0.0006 cm.
  - NH4-GenX: DI 0.00014, NaCl 0.001, SGW 0.002 cm.
  - Ratios (computed from printed values, not stated by authors): acid SGW/DI ~2.6 (text: ~3); NH4 NaCl/DI ~7.1; NH4 SGW/DI ~14.3 (text: ~14).
  - Counterion effect at electrolyte: NH4-GenX / GenX-acid ratio = ~2.3 in NaCl and ~3.3 in SGW (computed); in DI water NH4 is lower (0.00014 vs 0.00023).
- Ionic composition: SGW (Na, Ca, Mg, HCO3/SO4) gives larger K_i than NaCl (text p.7 l.539-542).
- Salt effect on column K_i: not separately quantified (K_i from columns in SGW not reported as separate numbers beyond the Table 2 R values).
- pH: single pH (7.7) for SGW; no pH variation.
- Co-surfactant: none tested.

## Not available / in SI / garbled

- SI not available: Table SI1 (PFOA and PFOS sand and Eustis comparisons, conditions), Table SI2 (optimised saturated model parameters), Figs SI1 (K_i vs C), SI2 (Freundlich isotherm), SI3-SI5 (saturated simulations), and the "Comparison of solid-phase adsorption for GenX, PFOA, and PFOS" section.
- Figure-only data not extracted: surface tension (Fig. 1), breakthrough curves (Figs 2-4), K_i vs concentration (Fig. SI1).
- Eq 1 to Eq 3 are garbled in the text layer; Eq 3 reconstructed above.
- K_i units inconsistent in text: "cm" (Eq 2, p.2 l.178), "cm3/cm2" (Eq 4, p.3 l.436), "cm-1" (p.8 l.930-932). Dimensionally K_i in cm; the cm-1 value is printed as in the paper.
- Batch sorption results: indeterminate (not usable).
- Table 1 (media properties): printed in text layer, read as: QD1 sand 73%, silt 17%, clay 10%, d50 0.22 mm, TOC 2.3%, Fe+Mn 328 ug/g; Eustis 96/1/3, d50 0.27 mm, TOC 0.38%, 333 ug/g; Vinton 97/1.8/1.2, d50 0.26 mm, TOC 0.09%, 1830 ug/g; QD2 90/5/5, d50 0.24 mm, TOC 0.05%, 365 ug/g; sand 100/0/0, d50 0.35 mm, TOC 0.04%, 227 ug/g. Note: the text (p.2 l.112-114) describes Vinton as the highest metal-oxide medium, consistent with this table.
- Temperature: not stated.
- Column flow rates and C0 for saturated experiments per medium: stated in Table 2 only as printed.
