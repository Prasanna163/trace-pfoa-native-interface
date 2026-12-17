# cheng2009: Acid Dissociation versus Molecular Association of Perfluoroalkyl Oxoacids: Environmental Implications

Source: Cheng, Psillakis, Hoffmann, Colussi. J. Phys. Chem. A 2009, 113, 8152-8156 (PDF in 01_literature/MODEL TESTING/jp9051352.pdf). Page numbers are journal pages (8152-8156).

## Conditions

- **Method:** pneumatically assisted electrospray ionisation MS, negative ion mode, HP 1100 MSD, direct infusion (p. 8153). Drying gas 10 L min-1, drying gas temperature 250 C, capillary voltage 3500 V, fragmentor (cone) voltage 30-150 V (70 V for titrations, 150 V for collision-induced dissociation) (p. 8153-8154). The drying-gas temperature is an instrument setting, not solution temperature.
- **Solutions:** 1-10 uM PFO or PFOS (Figs. 2-4: 10 uM; Fig. 5: 2 and 5 uM PFOA). ClO4- internal standard at 5-fold higher concentration (m/z 99, 101) (p. 8153). pH adjusted over 1.0-6.0 with HCl or NaOH "at constant ionic strength, unless otherwise specified" (p. 8153). The ionic strength value is not given in the text.
- **Specific media:** Fig. 2 and Fig. 3: 10 mM HCl (pH 2.0), water (pH 6.0-6.5), 10 mM NaCl (pH 7.0). Fig. 4 (titration): 10 uM in NaClO4, HCl 10 mM plus NaOH, total chloride held at 10 mM except at pH 1 (p. 8154 caption).
- **Validation (Fig. 1):** 100 uM NaClO4 with 100 uM n-hexanoic or n-octanoic acid; total chloride 1.0 mM by NaCl addition (p. 8153 caption).
- **Temperature:** solution temperature not stated.
- **Interfacial assumption:** the authors argue ESI ions reflect the interfacial composition and that interfacial pH is on average equal to bulk pH (p. 8153-8154).

## Data tables

No numeric data table in the main text. Key quantitative results (text, Table-equivalent):

| Quantity | Value | Conditions | Source |
|---|---|---|---|
| pKa(PFOSA) | < 1.0 (bound, not a value) | ESI-MS, pH 1.0-6.0, 10 uM | abstract p. 8152; p. 8154 text |
| pKa(PFOA) | < 1.0 (bound, not a value) | same | abstract p. 8152; p. 8154 text |
| K2 for 2 PFO + H+ <=> (PFO)2H | <= 4 x 10^7 M-2 (abstract) | ESI-MS | abstract p. 8152 |
| K2 (fit) | (3.9 +/- 0.3) x 10^7 M-2 | fit to Fig. 5 data using bulk concentrations; "upper limit" (p. 8154, p. 8155) | p. 8154 text |
| pKa, n-hexanoic acid | 4.81 +/- 0.05 | Fig. 1 validation, ESI signal vs pH | p. 8153 text |
| pKa, n-octanoic acid | 4.81 +/- 0.06 | Fig. 1 validation | p. 8153 text |
| [PFOSA]/[PFOS] and [PFOA]/[PFO], ocean waters at pH ~8.1 | "well below 10^-7" | estimate, 2 nM PFOA as upper bound | p. 8155 text |

**Literature values quoted by the authors (not their data; for context only):** PFOA pKa 2.8 and 3.8 from water/alcohol titrations; SPARC/COSMO and PM6 predictions pKa(PFOA) <= 0.7 (p. 8153 text).

## Fitted parameters reported by the authors

- **K2** (p. 8154, p. 8155): (3.9 +/- 0.3) x 10^7 M-2, fitted to the Fig. 5 ratio data using bulk concentration values. The authors state it should be "strictly considered an upper limit" (p. 8155).
- **Titration function** (Eq. 1, p. 8153): [A-]/[A]T = 1 / (1 + 10^(pKa - pH)). Used for the hexanoic and octanoic validation fits.
- **Clustering equilibrium** (Eq. 2, p. 8154): 2 PFO + H+ <=> (PFO)2H; K2 = ([PFO]T - [PFO]) / (2 [H+] [PFO]^2).
- **Speciation expression** (Eq. 3, p. 8154): [PFO] = 1/2 - 1/2 * [ ( -K2^-1 + sqrt( K2^-2 + 8 K2^-1 [PFO]T 10^-pH ) ) / ( 4 [PFO]T 10^-pH ) ]. Transcribed from the printed equation; the text layer garbles the bracket structure, so check against the PDF page before coding.
- **Fraction of dimer** (p. 8154): R = 2 [(PFO)2H-] / [PFO]T, plotted vs pH in Fig. 5.

No pKa for PFOA or PFOSA is fitted; only upper bounds (< 1.0) are given.

## pH / salt effects (numbers only)

- PFOS (m/z 499) signal, normalised, is independent of pH from pH 1.0 upward (p. 8154). Authors infer pKa(PFOSA) < 1.
- Sum of PFO-derived signals (2 I827 + I413 + I369) is independent of pH over pH 1-6 (p. 8154). Authors infer pKa(PFOA) < 1 and negligible undissociated PFOA at pH >= 1.
- Dimer (PFO)2H- detected in 10 mM HCl (pH 2.0) but not in 10 mM NaCl (pH 7.0) at the same ionic strength (p. 8154). No numeric signal values in text.
- (PFOS)2H not observed in 10 uM PFOS at pH 2.0 or 6.5 (p. 8153).
- Clustering proposed to be an intrinsic property, not an artefact (p. 8154).
- Environmental implication (p. 8155): neither PFOS nor PFO appreciably protonates or self-associates at environmental concentrations (2 nM bound) above pH ~1. Protonation may increase in acidified marine aerosols.

## Figure-only data (approximate)

- **Fig. 4** (p. 8154): ESI-MS intensity ratio [A]/[A]T vs pH (1-6), normalised. Read from Fig. 4, approx. (plus or minus 0.05):
  - PFOSA (black circles, m/z 499): about 1.0 at all pH values, roughly 0.98-1.08.
  - PFOA (red circles, I369 + I413 + 2 I827 relative to ClO4-): about 1.0, roughly 0.9-1.15 across pH 1-6, with the highest values (about 1.1-1.15) near pH 2-3 and lowest (about 0.9) near pH 4-5.
- **Fig. 5** (p. 8155): R = 2 I827 / (I369 + I413 + 2 I827) vs pH. Read from Fig. 5, approx. (plus or minus 0.03):
  - 2 uM PFOA (red triangles): about 0.27 at pH 1, about 0.25 at pH 2, about 0.10 at pH 3, about 0.02 at pH 4, about 0 at pH 5-6.
  - 5 uM PFOA (black triangles): about 0.30 at pH 1, falling to about 0.05 near pH 4, about 0 at pH 5-6.
  - 2 nM (blue triangles, calculated from the fitted K2 per the text, p. 8155): about 0.0-0.02 across pH 1-6. The caption omits this series; the plot legend and text include it.
- Mass spectra in Figs. 2 and 3 are shown as normalised intensities; the peak positions are the data, not the intensities.

## Not available / garbled

- **Ionic strength and solution temperature** are not reported. The paper says titrations were at constant ionic strength "unless otherwise specified" but does not give the value.
- **No pKa value** is reported for PFOA or PFOSA. Only the bound "< 1.0" is given. Any pKa in a model built on this paper must come from another source.
- **Eq. 3** is garbled in the text layer. Transcribed above from the printed form; verify against PDF p. 8154.
- **Fig. 5 caption** omits the 2 nM calculated series that the text and legend show.
- **Fig. 1 and Fig. 4** are plots; no tabulated intensity data. The 2 nM values are model outputs.
- **Supporting Information** (additional data) is not in the files.
- **Instrument-based interpretation:** the authors' inference that ESI samples the interfacial pH rests on their own validation (n-hexanoic/n-octanoic pKa matching bulk, p. 8153). This is an assumption the authors make, not an independent measurement.
