# Calcium data sets: search, test, refine (2026-12-16)

Headline: with the Ca-acetate binding constant (15 /M) and the MD crowding constants, v0.9 C-OH fits all nine
calcium tension curves from three labs without fitting anything. What it gets wrong is sodium at mM PFOA: every
lab's sodium curves are 10-30 times stronger than the model. The misses point at lateral cohesion at high coverage,
which the data say is about the same for Na and Ca (MD gave it to Ca only). Trace-level and column predictions are
unchanged by any of this.

Code: `02_analysis/checks/calcium_datasets/` (extract_vector_points.py, test_calcium_datasets.py,
refine_calcium_datasets.py, fit_na_crowding.py, plot_calcium_datasets.py; results_*.txt; fig_calcium_datasets.png).
No existing file was changed.

## Data sets (DOIs checked on Crossref)

| set | DOI | what | conditions | raw numbers? | file |
|---|---|---|---|---|---|
| Le et al. 2022, Sci Total Environ 819, 151987 | 10.1016/j.scitotenv.2021.151987 | tension curves, Fig. 1A (Na-PFOA in 0-500 mM NaCl), 1C (Ca-PFOA in 0-150 mM CaCl2), 1E (Na-PFOA in NaCl+CaCl2) | pendant drop, 20 C, pH 5-7, PFOA 1e-7 to 5e-3 M, single solute | figure only; read exactly from the vector PDF (marker centres, axis ticks) | le2022_fig1_ACE.csv (101 points) |
| Alraigi et al. 2026, Colloids Surf A 732, 139214 | 10.1016/j.colsurfa.2025.139214 | tension curves, Fig. 5c | PFOA free acid in DI, 0.06 M NaCl, 0.06 M CaCl2; Kibron probe, 60 min, 21 C; pH not stated | figure only; vector PDF | alraigi2026_fig5c_pfoa.csv (35 points) |
| Zhou et al. 2026, Langmuir 42, 6623 | 10.1021/acs.langmuir.5c04005 | gamma at 0.4 mM PFOA, Table 2 | PFOA free acid in none, 0.1 M NaCl, 10 and 100 mM CaCl2; Wilhelmy, 25 C; pH not stated | tabulated (with SD) | zhou2026_table2_pfoa.csv |
| Rong et al. 2026, ES&T | 10.1021/acs.est.6c10376 | Szyszkowski Kai Ca/Na 4.94; columns Ca/Na ~1 | 10 mM NaCl vs CaCl2, pH 5 | fit parameters only | 05_findings/rong2026_si/ |
| Li et al. 2020, J Hazard Mater | 10.1016/j.jhazmat.2020.123688 | column retardation, Ca/Na | pH 5.6, 6.8 ug/L, I 1.5/10/30 mM | in project already | regulated_interface.py |
| Brusseau & Van Glubt 2019, Water Res 161, 17 | 10.1016/j.watres.2019.05.095 | tension K, 0.01 M CaCl2 / NaCl = 10 | 25 C | K only (no curves) | independent_tests.py |
| Zhang et al. 2026, Environ Pollut 407, 128830 | 10.1016/j.envpol.2026.128830 | pendant drop, 1e-7 M PFOA with salt | gamma 55 to 35 mN/m at 0.1 uM PFOA | not used: a 20-37 mN/m drop at 0.1 uM is impossible for PFOA alone | none |

## Constants (fixed before the comparison)

Members E1-E4 as registered. Crowding from v0.9 SI S10/S13 (MD): F-free Gamma_m 2.63 umol/m2, a_Na -0.65, a_Ca +2.12;
F-tot Gamma_m 4, a_Na -2.80, a_Ca +1.36. Ca head binding K_h 15 /M (Ca-acetate log K1 1.18). Protonation pKa_s 2.2
(v0.9 SI). Each PFOA counter-ion as in the paper (Na, Ca, or H+ for the free acid). The tension curve is the model's own
Gibbs integral, including the counter-ion term (factor ~2 without salt). Comparison: Pi = gamma0(lab) - gamma, and the
concentration where Pi reaches 10 mN/m (lgC10).

## Results (member range; shift = model lgC10 - measured, + means the model needs more PFOA)

| set | condition | measured | v0.9 as registered | + crowding, Ca 15 /M, Na 0.82 /M (fixed) | verdict |
|---|---|---|---|---|---|
| Le C | Ca-PFOA, 0 / 1 / 10 / 150 mM CaCl2 | lgC10 -3.72 / -3.94 / -4.31 / -4.65 | never reaches 10 mN/m (150 mM: +1.3) | shift -0.22 to +0.14, RMSE 0.6-2.2 mN/m | pass |
| Le E | Na-PFOA, 1+0.5, 10+5, 100+50 mM NaCl+CaCl2 | -3.85 / -4.20 / -4.57 | +1.3 to +1.5 or never | -0.14 to +0.02, RMSE 0.7-1.6 | pass |
| Alraigi | 0.06 M CaCl2 | -4.72 | +1.5 | +0.05 to +0.12, RMSE 3.4-4.1 | pass |
| Zhou | Pi at 0.4 mM, 10 / 100 mM CaCl2 | 28.5 / 34.2 mN/m | 5 / 8 | 24-25 / 29-30 (F-tot: 25-28 / 33-35) | pass (within 15%) |
| Le A | Na-PFOA, 0-500 mM NaCl | -2.89 to -4.67 | +1.4 to +1.6, Pi at top 1/3 of measured | +0.8 to +1.3 | miss (Na) |
| Alraigi | DI / 0.06 M NaCl | -3.48 / -4.10 | never / +1.4 | never / +1.3 | miss (Na) |
| Zhou | Pi at 0.4 mM, none / 100 mM NaCl | 19.4 / 22.9 | 1.0 / 5 | 1.0 / 6 | miss (Na) |
| Rong tension | Szyszkowski Ca/Na at 2.5 uM | 4.94 | 1.5-1.7 | 5.3-5.7 (direct K 2.4-2.6) | pass through the pipeline |
| Rong columns | Ca/Na, trace | ~1 | 1.2-1.8 | 1.3-1.9 | miss, as before |
| Li 2021 columns | Ca/Na at 1.5 / 10 / 30 mM | 2.26 / 1.13 / 1.06 | 1.2-3.1 / 1.4-2.2 / 1.4-1.8, chi2 31-48 | unchanged, chi2 31-47 | partial, as before |
| BV 2019 | tension K, CaCl2/NaCl 0.01 M | 10 | trace 1.5-2.2 | not reproduced like with like (no curves) | not tested |

Without the Ca term (crowding only, K_h 0) every Ca curve stays 0.6-1.0 log too weak, so the head binding is needed;
at the acetate value it is enough. Because the Na curves are too weak, the Ca/Na "gains" come out too large: e.g. 10 mM
CaCl2 vs 50 mM NaCl measured 2.6, model 50; Alraigi 0.06 M CaCl2/NaCl measured 4.1, model 68.

## What the misses support

1. Ca head binding at the independent acetate constant (15 /M): supported by nine Ca curves from three labs. A larger
   Ca-specific constant (160 /M, what Rong's 4.94 alone would need at 2.5 uM) is not supported: the Ca curves pass at 15.
2. The systematic miss is sodium at high coverage, in every lab and every salt level, so a missing term common to the
   monolayer, not a calcium term. Na head binding at an independent value (0.82 /M, Kralchevsky et al. 1999 Langmuir
   15, 2351, doi 10.1021/la981127t, for dodecyl sulfate) closes only 0.3-0.6 of the 1.4-2.0 log gap.
3. Fitted, reported separately: one cohesion constant a_Na fitted on Le A only runs to the edge of the stable range,
   a_Na >= 2.2 (RMSE 3.6-4.7 mN/m), i.e. the same as the MD Ca value 2.12. Held out: Alraigi NaCl shift +1.3 -> +0.4;
   Zhou 0.1 M NaCl Pi 6 -> 17 (measured 23); Zhou Ca/Na Pi ratios 1.25-1.28 and 1.47-1.53 vs measured 1.25 and 1.49
   (with protonation on the local pH). Le Ca/Na gains are still 2-3x high. Reading: the lateral cohesion is about the
   same for Na and Ca; MD's negative Na value is contradicted by all Na tension curves.
4. Free-acid sets without salt (Alraigi DI, Zhou none) also need protonation on the local pH (pKa_s 2.2 x e^phi0);
   with it, Alraigi DI goes from never reaching 10 mN/m to a shift of +0.5.

Caveats: these are mM tension data, where coverage is high; a near 2 is the condensation edge of the Frumkin isotherm
(the kinks in the figure), so the high-coverage numbers are fragile. pH is not reported for the acid sets; Le gives 5-7
(results change by <10% between 5 and 7). None of the refinements changes trace-level or column predictions (the
terms vanish at low coverage), so the Rong column (~1) and Li 30 mM misses are where they were.
